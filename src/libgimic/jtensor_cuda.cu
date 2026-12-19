/*
 * Current tensor evaluation with CUDA and cuBLAS.
 *
 * Back end of jtensor_offload.F90, which flattens the basis set and the
 * density matrices and calls the four functions at the end of this file.
 * Grid points are processed in blocks of up to npb points. With phi the
 * basis functions, g their gradient, D the density matrix and P_b the
 * perturbed density matrices, one block takes
 *
 *   1. one kernel for phi and g at every point of the block,
 *   2. seven matrix products per spin (cublasDgemm):
 *          y0 = D phi,   w_m = D^T g_m,   z_b = P_b^T phi,
 *   3. one kernel that sums the products into the tensor of each point.
 *
 * The GIAO derivatives of the basis functions are phi and g times
 * components of r x R_atom and of R_atom, so they are not stored: the
 * second kernel sums each shell first and multiplies the sums by the
 * factors of its atom. The terms are those of contract_batch in
 * jtensor.F90; D is not assumed to be symmetric.
 *
 * All block arrays are stored with the point index running fastest, so
 * that neighbouring threads touch neighbouring memory.
 *
 * This file is written in the common subset of C and CUDA C++. Compiled
 * by nvcc it runs on the GPU. Included from jtensor_cuda_host.c it is
 * compiled as C and runs the same kernels in loops on the host, with the
 * matrix products done by the BLAS GIMIC is linked to. That build exists
 * for testing: it exercises everything here except the CUDA calls
 * themselves.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifdef __CUDACC__
#include <cuda_runtime.h>
#include <cublas_v2.h>
#define KERNEL_FN __device__ __forceinline__ static
#else
#define KERNEL_FN static inline
#endif

#define GIMIC_MAX_L 5     /* MAX_L in globals.f90 */
#define GIMIC_MAXCOMP 21  /* Cartesian components for l = MAX_L */
#define GIMIC_ZETA 0.5    /* ZETA in globals.f90 */

/* Everything the kernels read or write; all pointers are device memory. */
typedef struct {
    int nv;     /* basis functions */
    int nctr;   /* contractions (shells) */
    int ld;     /* leading dimension of the block arrays = npb */
    int giao;
    /* basis set */
    const double *at_coord;  /* (3,natoms) */
    const int *ctr_atom;     /* atom of the shell, from 0 */
    const int *ctr_l;        /* angular momentum */
    const int *ctr_ncomp;    /* Cartesian components */
    const int *ctr_pos;      /* first basis function, from 0 */
    const int *ctr_pf0;      /* first primitive, from 0 */
    const int *ctr_npf;      /* primitives */
    const double *ctr_thrs;  /* screening radius */
    const double *pf_xp;     /* exponents */
    const double *pf_ncc;    /* normalised contraction coefficients */
    const int *nlm;          /* (3,GIMIC_MAXCOMP,0:GIMIC_MAX_L) Cartesian powers */
    /* block arrays */
    const double *rr;        /* (3,ld) points */
    const double *dia;       /* (3,ld) dia_vector of the points, see jtensor.F90 */
    unsigned char *scr;      /* (ld,nctr) 1 if the shell is screened at the point */
    double *bf;              /* (ld,nv) phi */
    double *dr;              /* (ld,nv,3) g */
    const double *y0;        /* (ld,nv) D phi */
    const double *w;         /* (ld,nv,3) D^T g_m, GIAO only */
    const double *z;         /* (ld,nv,3) P_b^T phi */
    double *ct;              /* (9,ld) tensors */
    double *rho;             /* (ld) electron density */
} gimic_dev_t;

/*
 * Basis functions and gradients of shell c at point ip
 * (cgto_dr in caos.f90, screening as filter_screened in basis.f90).
 */
KERNEL_FN void eval_shell(const gimic_dev_t *g, int ip, int c)
{
    const size_t ld = (size_t)g->ld;
    const size_t nv = (size_t)g->nv;
    const int ia = g->ctr_atom[c];
    const int nc = g->ctr_ncomp[c];
    const int l = g->ctr_l[c];
    const size_t pos = (size_t)g->ctr_pos[c];
    const double dx = g->rr[3*ip] - g->at_coord[3*ia];
    const double dy = g->rr[3*ip + 1] - g->at_coord[3*ia + 1];
    const double dz = g->rr[3*ip + 2] - g->at_coord[3*ia + 2];
    const double r2 = dx*dx + dy*dy + dz*dz;
    double rp[3][GIMIC_MAX_L + 1];
    double bfval = 0.0, dbfval = 0.0;
    int i, jp;

    if (sqrt(r2) > g->ctr_thrs[c]) {
        g->scr[ip + ld*c] = 1;
        for (i = 0; i < nc; i++) {
            const size_t k = ip + ld*(pos + i);
            g->bf[k] = 0.0;
            g->dr[k] = 0.0;
            g->dr[k + ld*nv] = 0.0;
            g->dr[k + 2*ld*nv] = 0.0;
        }
        return;
    }
    g->scr[ip + ld*c] = 0;

    /* radial part and, in dbfval, -1/(2r) times its derivative */
    for (jp = g->ctr_pf0[c]; jp < g->ctr_pf0[c] + g->ctr_npf[c]; jp++) {
        const double q = g->pf_ncc[jp]*exp(-g->pf_xp[jp]*r2);
        bfval += q;
        dbfval += g->pf_xp[jp]*q;
    }

    rp[0][0] = 1.0;
    rp[1][0] = 1.0;
    rp[2][0] = 1.0;
    for (i = 1; i <= l; i++) {
        rp[0][i] = rp[0][i-1]*dx;
        rp[1][i] = rp[1][i-1]*dy;
        rp[2][i] = rp[2][i-1]*dz;
    }

    for (i = 0; i < nc; i++) {
        const int *n = g->nlm + 3*(i + GIMIC_MAXCOMP*l);
        const int n1 = n[0], n2 = n[1], n3 = n[2];
        const double p = rp[0][n1]*rp[1][n2]*rp[2][n3];
        const size_t k = ip + ld*(pos + i);
        double g1 = -2.0*dx*p*dbfval;
        double g2 = -2.0*dy*p*dbfval;
        double g3 = -2.0*dz*p*dbfval;

        if (n1 > 0) g1 += n1*rp[0][n1-1]*rp[1][n2]*rp[2][n3]*bfval;
        if (n2 > 0) g2 += n2*rp[0][n1]*rp[1][n2-1]*rp[2][n3]*bfval;
        if (n3 > 0) g3 += n3*rp[0][n1]*rp[1][n2]*rp[2][n3-1]*bfval;
        g->bf[k] = p*bfval;
        g->dr[k] = g1;
        g->dr[k + ld*nv] = g2;
        g->dr[k + 2*ld*nv] = g3;
    }
}

/*
 * Tensor of one spin at point ip, times sgn, stored in ct(:,ip) or, with
 * accumulate, added to it (contract_batch in jtensor.F90). ct(m+3*(b-1))
 * is the component with derivative m and magnetic field b. The electron
 * density of the spin goes to rho(ip) in the same way.
 */
KERNEL_FN void reduce_point(const gimic_dev_t *g, int ip, double sgn,
                            int accumulate, int use_para, int use_dia)
{
    const size_t ld = (size_t)g->ld;
    const size_t nv = (size_t)g->nv;
    const double x = g->rr[3*ip];
    const double y = g->rr[3*ip + 1];
    const double z = g->rr[3*ip + 2];
    double ppd[9], gia[9];
    double diapam = 0.0;
    int c, i, b, m, k;

    for (k = 0; k < 9; k++) {
        ppd[k] = 0.0;
        gia[k] = 0.0;
    }

    for (c = 0; c < g->nctr; c++) {
        const int nc = g->ctr_ncomp[c];
        const size_t pos = (size_t)g->ctr_pos[c];
        double s0 = 0.0;
        double sg[3], sw[3];

        if (g->scr[ip + ld*c]) continue; /* phi = g = 0 */
        sg[0] = sg[1] = sg[2] = 0.0;
        sw[0] = sw[1] = sw[2] = 0.0;

        for (i = 0; i < nc; i++) {
            const size_t q = ip + ld*(pos + i);
            const double v = g->bf[q];
            const double d = g->y0[q];
            double gr[3];

            gr[0] = g->dr[q];
            gr[1] = g->dr[q + ld*nv];
            gr[2] = g->dr[q + 2*ld*nv];
            s0 += d*v;
            for (b = 0; b < 3; b++) {
                const double pb = g->z[q + b*ld*nv];
                ppd[3*b] += pb*gr[0];
                ppd[3*b + 1] += pb*gr[1];
                ppd[3*b + 2] += pb*gr[2];
            }
            if (g->giao) {
                for (m = 0; m < 3; m++) {
                    sg[m] += d*gr[m];
                    sw[m] += v*g->w[q + m*ld*nv];
                }
            }
        }
        diapam += s0;

        if (g->giao) {
            /*
             * For the functions of one atom at R, with bb = r x R:
             *   d phi/dB_b     = bb_b phi
             *   d2 phi/dr_m dB_b = bb_b g_m + (dbb_b/dr_m) phi
             * (mkdbop, dfdb and d2fdrdb in bfeval.f90). The first gives
             * -bb_b sw_m (prsp1), the second bb_b sg_m and the s0 terms
             * (prsp2).
             */
            const int ia = g->ctr_atom[c];
            const double rx = g->at_coord[3*ia];
            const double ry = g->at_coord[3*ia + 1];
            const double rz = g->at_coord[3*ia + 2];
            double bb[3];

            bb[0] = y*rz - z*ry;
            bb[1] = z*rx - x*rz;
            bb[2] = x*ry - y*rx;
            for (b = 0; b < 3; b++) {
                for (m = 0; m < 3; m++) {
                    gia[3*b + m] += bb[b]*(sg[m] - sw[m]);
                }
            }
            gia[1] += rz*s0;
            gia[2] -= ry*s0;
            gia[3] -= rz*s0;
            gia[5] += rx*s0;
            gia[6] += ry*s0;
            gia[7] -= rx*s0;
        }
    }

    for (k = 0; k < 9; k++) {
        ppd[k] = use_para ? GIMIC_ZETA*ppd[k] + GIMIC_ZETA*gia[k] : 0.0;
    }
    if (use_dia) {
        /* the diamagnetic part only contributes off the diagonal */
        const double d1 = diapam*g->dia[3*ip];
        const double d2 = diapam*g->dia[3*ip + 1];
        const double d3 = diapam*g->dia[3*ip + 2];

        ppd[3] += d3;
        ppd[6] -= d2;
        ppd[1] -= d3;
        ppd[7] += d1;
        ppd[2] += d2;
        ppd[5] -= d1;
    }
    for (k = 0; k < 9; k++) {
        if (accumulate) {
            g->ct[9*(size_t)ip + k] += sgn*ppd[k];
        } else {
            g->ct[9*(size_t)ip + k] = sgn*ppd[k];
        }
    }
    if (accumulate) {
        g->rho[ip] += sgn*diapam;
    } else {
        g->rho[ip] = sgn*diapam;
    }
}

/* ------------------------------------------------------------------ */
/* Device layer: memory, kernel launches and matrix products           */
/* ------------------------------------------------------------------ */

static char errmsg[256] = "";

#ifdef __CUDACC__

static cublasHandle_t blas;
static int have_blas = 0;

static int cuda_failed(cudaError_t e, const char *what)
{
    if (e == cudaSuccess) return 0;
    snprintf(errmsg, sizeof errmsg, "%s: %s", what, cudaGetErrorString(e));
    return 1;
}

static int dev_alloc(void **p, size_t bytes)
{
    return cuda_failed(cudaMalloc(p, bytes), "cudaMalloc");
}

static void dev_free(void *p)
{
    if (p) cudaFree(p);
}

static int dev_put(void *dst, const void *src, size_t bytes)
{
    return cuda_failed(cudaMemcpy(dst, src, bytes, cudaMemcpyHostToDevice),
                       "copy to the device");
}

static int dev_get(void *dst, const void *src, size_t bytes)
{
    /* also reports a failure of the kernels that ran before it */
    return cuda_failed(cudaMemcpy(dst, src, bytes, cudaMemcpyDeviceToHost),
                       "kernels or copy from the device");
}

__global__ void eval_kernel(gimic_dev_t g, int np)
{
    const size_t t = (size_t)blockIdx.x*blockDim.x + threadIdx.x;

    if (t < (size_t)np*g.nctr) eval_shell(&g, (int)(t % np), (int)(t/np));
}

__global__ void reduce_kernel(gimic_dev_t g, int np, double sgn,
                              int accumulate, int use_para, int use_dia)
{
    const size_t t = (size_t)blockIdx.x*blockDim.x + threadIdx.x;

    if (t < (size_t)np) {
        reduce_point(&g, (int)t, sgn, accumulate, use_para, use_dia);
    }
}

#define THREADS 256

static int run_eval(const gimic_dev_t *g, int np)
{
    const size_t n = (size_t)np*g->nctr;

    eval_kernel<<<(unsigned)((n + THREADS - 1)/THREADS), THREADS>>>(*g, np);
    return cuda_failed(cudaGetLastError(), "launch of the basis kernel");
}

static int run_reduce(const gimic_dev_t *g, int np, double sgn,
                      int accumulate, int use_para, int use_dia)
{
    reduce_kernel<<<(unsigned)((np + THREADS - 1)/THREADS), THREADS>>>(
        *g, np, sgn, accumulate, use_para, use_dia);
    return cuda_failed(cudaGetLastError(), "launch of the contraction kernel");
}

/* c(m,n) = a(m,k) b(k,n), or a(m,k) b(n,k)^T with transb */
static int dev_gemm(int transb, int m, int n, int k, const double *a, int lda,
                    const double *b, int ldb, double *c, int ldc)
{
    const double one = 1.0, zero = 0.0;
    cublasStatus_t s = cublasDgemm(blas, CUBLAS_OP_N,
                                   transb ? CUBLAS_OP_T : CUBLAS_OP_N,
                                   m, n, k, &one, a, lda, b, ldb, &zero, c, ldc);

    if (s == CUBLAS_STATUS_SUCCESS) return 0;
    snprintf(errmsg, sizeof errmsg, "cublasDgemm failed with status %d", (int)s);
    return 1;
}

#else /* host build */

/* in jtensor_offload.F90: dgemm, or loops in a build without BLAS */
void gimic_host_dgemm(int transb, int m, int n, int k, const double *a, int lda,
                      const double *b, int ldb, double *c, int ldc);

static int dev_alloc(void **p, size_t bytes)
{
    *p = malloc(bytes ? bytes : 1);
    if (*p) return 0;
    snprintf(errmsg, sizeof errmsg, "out of memory (%.1f MB)", bytes/1.0e6);
    return 1;
}

static void dev_free(void *p)
{
    free(p);
}

static int dev_put(void *dst, const void *src, size_t bytes)
{
    memcpy(dst, src, bytes);
    return 0;
}

static int dev_get(void *dst, const void *src, size_t bytes)
{
    memcpy(dst, src, bytes);
    return 0;
}

static int run_eval(const gimic_dev_t *g, int np)
{
    int c, ip;

#pragma omp parallel for private(ip)
    for (c = 0; c < g->nctr; c++) {
        for (ip = 0; ip < np; ip++) eval_shell(g, ip, c);
    }
    return 0;
}

static int run_reduce(const gimic_dev_t *g, int np, double sgn,
                      int accumulate, int use_para, int use_dia)
{
    int ip;

#pragma omp parallel for
    for (ip = 0; ip < np; ip++) {
        reduce_point(g, ip, sgn, accumulate, use_para, use_dia);
    }
    return 0;
}

static int dev_gemm(int transb, int m, int n, int k, const double *a, int lda,
                    const double *b, int ldb, double *c, int ldc)
{
    gimic_host_dgemm(transb, m, n, k, a, lda, b, ldb, c, ldc);
    return 0;
}

#endif

/* ------------------------------------------------------------------ */
/* Driver                                                              */
/* ------------------------------------------------------------------ */

static gimic_dev_t dev;
static int ready = 0;
static int nspin = 0, npb = 0;
static double *dmat = NULL;   /* (nv,nv,nspin) on the device */
static double *pmat = NULL;   /* (nv,nv,3,nspin) on the device */

/* device copy of n bytes of host memory */
static int upload(void **p, const void *src, size_t bytes)
{
    if (dev_alloc(p, bytes)) return 1;
    return dev_put(*p, src, bytes);
}

/* device copy of n indices, shifted to count from 0 */
static int upload_index(const int **p, const int *src, int n, int shift)
{
    int *tmp = (int *)malloc(sizeof(int)*(size_t)(n > 0 ? n : 1));
    void *d = NULL;
    int i, failed;

    if (!tmp) {
        snprintf(errmsg, sizeof errmsg, "out of memory");
        return 1;
    }
    for (i = 0; i < n; i++) tmp[i] = src[i] - shift;
    failed = upload(&d, tmp, sizeof(int)*(size_t)n);
    free(tmp);
    *p = (const int *)d;
    return failed;
}

/* device array dev.field: a copy of host memory, or uninitialised */
#define PUT(field, type, src, bytes) \
    do { \
        p = NULL; \
        failed = failed || upload(&p, src, bytes); \
        dev.field = (type)p; \
    } while (0)
#define NEW(field, type, bytes) \
    do { \
        p = NULL; \
        failed = failed || dev_alloc(&p, bytes); \
        dev.field = (type)p; \
    } while (0)

#ifdef __cplusplus
extern "C" {
#endif

/* number of CUDA devices; 0 in the host build */
int gimic_cuda_ndevices(void)
{
#ifdef __CUDACC__
    int n = 0;

    if (cudaGetDeviceCount(&n) != cudaSuccess) return 0;
    return n;
#else
    return 0;
#endif
}

/* 1 if this is the host build of the CUDA code */
int gimic_cuda_emulated(void)
{
#ifdef __CUDACC__
    return 0;
#else
    return 1;
#endif
}

/* reason for the last failure */
void gimic_cuda_errmsg(char *buf, int len)
{
    int i;

    for (i = 0; i < len; i++) buf[i] = ' ';
    for (i = 0; i < len && errmsg[i]; i++) buf[i] = errmsg[i];
}

void gimic_cuda_finalize(void)
{
    dev_free((void *)dev.at_coord);
    dev_free((void *)dev.ctr_atom);
    dev_free((void *)dev.ctr_l);
    dev_free((void *)dev.ctr_ncomp);
    dev_free((void *)dev.ctr_pos);
    dev_free((void *)dev.ctr_pf0);
    dev_free((void *)dev.ctr_npf);
    dev_free((void *)dev.ctr_thrs);
    dev_free((void *)dev.pf_xp);
    dev_free((void *)dev.pf_ncc);
    dev_free((void *)dev.nlm);
    dev_free((void *)dev.rr);
    dev_free((void *)dev.scr);
    dev_free((void *)dev.bf);
    dev_free((void *)dev.dr);
    dev_free((void *)dev.y0);
    dev_free((void *)dev.w);
    dev_free((void *)dev.z);
    dev_free((void *)dev.ct);
    dev_free((void *)dev.rho);
    dev_free((void *)dev.dia);
    dev_free(dmat);
    dev_free(pmat);
    memset(&dev, 0, sizeof dev);
    dmat = NULL;
    pmat = NULL;
#ifdef __CUDACC__
    if (have_blas) cublasDestroy(blas);
    have_blas = 0;
#endif
    ready = 0;
}

/*
 * Copy the basis set and the density matrices to the device and allocate
 * the block arrays.
 *
 * device       CUDA device to use
 * npb_request  points per block, or 0 to choose it from the free memory
 * ctr_atom, ctr_pos, ctr_pf0 count from 1, as in Fortran
 * dmat0(nv,nv,nspin), pmat0(nv,nv,3,nspin): D and P_b, not transposed
 * npb_out      points per block
 * mem_out      device memory used, in bytes
 * name         device name, blank padded to name_len characters
 *
 * Returns 0, or 1 after a failure; gimic_cuda_errmsg() then gives the
 * reason and nothing is left allocated.
 */
int gimic_cuda_init(int device, int nv, int natoms, int nctr, int npf,
                    int nspin_in, int giao, int max_l, int maxcomp,
                    int npb_request, const double *at_coord,
                    const int *ctr_atom, const int *ctr_l, const int *ctr_ncomp,
                    const int *ctr_pos, const int *ctr_pf0, const int *ctr_npf,
                    const double *ctr_thrs, const double *pf_xp,
                    const double *pf_ncc, const int *nlm, const double *dmat0,
                    const double *pmat0, int *npb_out, double *mem_out,
                    char *name, int name_len)
{
    const size_t n2 = (size_t)nv*(size_t)nv;
    const size_t fixed = n2*8*4*(size_t)nspin_in;
    /* block arrays, per point: bf, dr, y0, z, with GIAOs w; scr, rr, dia, ct, rho */
    const size_t per_point = (size_t)nv*8*(giao ? 11 : 8) + (size_t)nctr + 128;
    double budget;
    int failed = 0;
    int i;
    void *p;

    if (ready) gimic_cuda_finalize();
    memset(&dev, 0, sizeof dev);
    errmsg[0] = 0;
    for (i = 0; i < name_len; i++) name[i] = ' ';

    if (max_l != GIMIC_MAX_L || maxcomp != GIMIC_MAXCOMP) {
        snprintf(errmsg, sizeof errmsg,
                 "MAX_L and MAXCOMP differ between jtensor_offload.F90 and jtensor_cuda.cu");
        return 1;
    }

#ifdef __CUDACC__
    {
        cudaDeviceProp prop;
        size_t free_mem = 0, total_mem = 0;

        if (cuda_failed(cudaSetDevice(device), "cudaSetDevice")) return 1;
        if (cuda_failed(cudaGetDeviceProperties(&prop, device),
                        "cudaGetDeviceProperties")) return 1;
        for (i = 0; i < name_len && prop.name[i]; i++) name[i] = prop.name[i];
        if (cuda_failed(cudaMemGetInfo(&free_mem, &total_mem),
                        "cudaMemGetInfo")) return 1;
        if (cublasCreate(&blas) != CUBLAS_STATUS_SUCCESS) {
            snprintf(errmsg, sizeof errmsg, "cublasCreate failed");
            return 1;
        }
        have_blas = 1;
        /* leave room for cuBLAS and for other users of the device */
        budget = 0.8*(double)free_mem - (double)fixed;
        if (budget > 8.0e9) budget = 8.0e9;
        npb = 32768;
    }
#else
    (void)device;
    {
        const char *host = "host";

        for (i = 0; i < name_len && host[i]; i++) name[i] = host[i];
    }
    budget = 1.5e9;
    npb = 4096;
#endif

    if (npb_request > 0) {
        npb = npb_request;
    } else {
        if (budget < 64.0*(double)per_point) {
            snprintf(errmsg, sizeof errmsg,
                     "not enough device memory: %.1f MB for the density matrices, "
                     "%.1f MB per 64 grid points", fixed/1.0e6, 64.0*per_point/1.0e6);
            gimic_cuda_finalize();
            return 1;
        }
        if ((double)npb*(double)per_point > budget) {
            npb = (int)(budget/(double)per_point);
        }
    }

    nspin = nspin_in;
    dev.nv = nv;
    dev.nctr = nctr;
    dev.ld = npb;
    dev.giao = giao;

    PUT(at_coord, const double *, at_coord, 8*3*(size_t)natoms);
    failed = failed || upload_index(&dev.ctr_atom, ctr_atom, nctr, 1);
    failed = failed || upload_index(&dev.ctr_l, ctr_l, nctr, 0);
    failed = failed || upload_index(&dev.ctr_ncomp, ctr_ncomp, nctr, 0);
    failed = failed || upload_index(&dev.ctr_pos, ctr_pos, nctr, 1);
    failed = failed || upload_index(&dev.ctr_pf0, ctr_pf0, nctr, 1);
    failed = failed || upload_index(&dev.ctr_npf, ctr_npf, nctr, 0);
    PUT(ctr_thrs, const double *, ctr_thrs, 8*(size_t)nctr);
    PUT(pf_xp, const double *, pf_xp, 8*(size_t)npf);
    PUT(pf_ncc, const double *, pf_ncc, 8*(size_t)npf);
    failed = failed || upload_index(&dev.nlm, nlm,
                                    3*GIMIC_MAXCOMP*(GIMIC_MAX_L + 1), 0);
    p = NULL;
    failed = failed || upload(&p, dmat0, 8*n2*(size_t)nspin);
    dmat = (double *)p;
    p = NULL;
    failed = failed || upload(&p, pmat0, 8*n2*3*(size_t)nspin);
    pmat = (double *)p;

    NEW(rr, const double *, 8*3*(size_t)npb);
    NEW(dia, const double *, 8*3*(size_t)npb);
    NEW(scr, unsigned char *, (size_t)npb*(size_t)nctr);
    NEW(bf, double *, 8*(size_t)npb*nv);
    NEW(dr, double *, 8*(size_t)npb*nv*3);
    NEW(y0, const double *, 8*(size_t)npb*nv);
    if (giao) NEW(w, const double *, 8*(size_t)npb*nv*3);
    NEW(z, const double *, 8*(size_t)npb*nv*3);
    NEW(ct, double *, 8*9*(size_t)npb);
    NEW(rho, double *, 8*(size_t)npb);

    if (failed) {
        /* keep the reason: finalize does not touch errmsg */
        gimic_cuda_finalize();
        return 1;
    }

    *npb_out = npb;
    *mem_out = (double)fixed + (double)npb*(double)per_point;
    ready = 1;
    return 0;
}

/*
 * Tensors ct(9,np) at the points r(3,np), np <= npb; dia(3,np) is the
 * vector that gives the diamagnetic current times the density:
 *   ct = sum over the nterm terms of sgn[i] times the tensor of spin
 *   spin[i] (1 = alpha, 2 = beta), and, unless rho is NULL, rho(np) = the
 *   same sum of the electron densities.
 * Returns 0, or 1 after a failure.
 */
int gimic_cuda_block(int np, const double *r, const double *dia, int nterm,
                     const int *spin, const double *sgn, int use_para, int use_dia, double *ct,
                     double *rho)
{
    const size_t nv = (size_t)dev.nv;
    const size_t mat = (size_t)dev.ld*nv; /* one block array of a matrix */
    const int n = dev.nv, ld = dev.ld;
    int i, b;

    if (!ready) {
        snprintf(errmsg, sizeof errmsg, "gimic_cuda_block: not initialized");
        return 1;
    }
    if (np < 1 || np > npb) {
        snprintf(errmsg, sizeof errmsg, "gimic_cuda_block: %d points, block size %d",
                 np, npb);
        return 1;
    }

    if (dev_put((void *)dev.rr, r, 8*3*(size_t)np)) return 1;
    if (dev_put((void *)dev.dia, dia, 8*3*(size_t)np)) return 1;
    if (run_eval(&dev, np)) return 1;

    for (i = 0; i < nterm; i++) {
        const double *d, *pm;

        if (spin[i] < 1 || spin[i] > nspin) {
            snprintf(errmsg, sizeof errmsg, "gimic_cuda_block: spin %d of %d",
                     spin[i], nspin);
            return 1;
        }
        d = dmat + nv*nv*(size_t)(spin[i] - 1);
        pm = pmat + nv*nv*3*(size_t)(spin[i] - 1);
        /* row p of y0 is (D phi_p)^T = phi_p^T D^T */
        if (dev_gemm(1, np, n, n, dev.bf, ld, d, n, (double *)dev.y0, ld)) return 1;
        for (b = 0; b < 3; b++) {
            /* row p of z_b is (P_b^T phi_p)^T = phi_p^T P_b */
            if (dev_gemm(0, np, n, n, dev.bf, ld, pm + nv*nv*b, n,
                         (double *)dev.z + mat*b, ld)) return 1;
            /* row p of w_m is (D^T g_m,p)^T = g_m,p^T D */
            if (dev.giao && dev_gemm(0, np, n, n, dev.dr + mat*b, ld, d, n,
                                     (double *)dev.w + mat*b, ld)) return 1;
        }
        if (run_reduce(&dev, np, sgn[i], i > 0, use_para, use_dia)) return 1;
    }

    if (dev_get(ct, dev.ct, 8*9*(size_t)np)) return 1;
    if (rho && dev_get(rho, dev.rho, 8*(size_t)np)) return 1;
    return 0;
}

#ifdef __cplusplus
}
#endif
