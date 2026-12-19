/*
 * Host build of the CUDA current-tensor code, used when GIMIC is built
 * without CUDA. It runs the kernels of jtensor_cuda.cu in loops on the
 * CPU, so that the tests cover them (GIMIC_OFFLOAD=cuda).
 */
#include "jtensor_cuda.cu"
