"""Prototype of the stagnation analysis planned for GIMIC (calc=stagnation).  25 December 2026.

Traces the lines on which the current density J is parallel to the magnetic field B (both components
of J perpendicular to B vanish), classifies them (diatropic vortex, paratropic vortex, saddle), and
finds the true stagnation points (J = 0) as the zeros of the component of J along B on those lines.

The tracer works on any function J(points) -> vectors.  As a library:
    lines, planes = analyse(J, bvec, centre, radius, zmax, rho=None)
From the command line, for the test molecules (PySCF, PBE0, London orbitals):
    python stagnation_prototype.py MOLECULE BASIS GIMIC_REPO PYSCF_PROPERTIES_REPO OUTDIR
    python stagnation_prototype.py selftest
Units: bohr; J in nA/T per bohr^2 for the molecules.
"""
import json, os, sys, time
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

KINDS = ('paratropic vortex', 'diatropic vortex', 'saddle', 'undefined (line across B)')


def frame(b):
    b = np.asarray(b, float) / np.linalg.norm(b)
    a = np.eye(3)[np.argmin(abs(b))]
    e1 = np.cross(b, a); e1 /= np.linalg.norm(e1)
    return np.array([e1, np.cross(b, e1), b])          # rows: e1, e2, b (right-handed)


class Field:
    """J and its Jacobian (central differences of the analytic current) in the frame of the field."""

    def __init__(self, J, bvec, h=1e-3):
        self.J, self.E, self.h, self.neval = J, frame(bvec), h, 0

    def val(self, r):
        r = np.atleast_2d(r); self.neval += len(r)
        return self.J(r) @ self.E.T                    # components along e1, e2, b

    def jac(self, r):
        """J (3) and G[a, c] = d J_a / d x_c, J in the field frame, x Cartesian."""
        r = np.asarray(r, float)
        d = np.vstack([r, r + self.h * np.eye(3), r - self.h * np.eye(3)])
        j = self.val(d)
        return j[0], ((j[1:4] - j[4:7]) / (2 * self.h)).T


def classify(G, E):
    """Type of a zero of the perpendicular current from the 2x2 Jacobian in the plane normal to B."""
    M = G[:2] @ E[:2].T
    if np.linalg.det(M) < 0:
        return 2
    return 1 if M[1, 0] - M[0, 1] > 0 else 0           # curl along B > 0: diatropic (GIMIC convention)


def newton_plane(F, r, n, tol=1e-10, itmax=20, maxmove=0.5):
    """Zero of the perpendicular current in the plane through r with normal n."""
    q = np.array(r, float)
    for _ in range(itmax):
        f, G = F.jac(q)
        if np.hypot(f[0], f[1]) < tol:
            return q, f, G
        try:
            q = q - np.linalg.solve(np.vstack([G[:2], n]), [f[0], f[1], 0.])
        except np.linalg.LinAlgError:
            return None
        if np.linalg.norm(q - r) > maxmove:
            return None
    return None


def seeds_in_plane(F, centre, z, radius, step, rho=None, rho_min=1e-4):
    E = F.E; g = np.arange(-radius - 0.37 * step, radius + step, step)   # shifted off symmetry elements
    U, V = np.meshgrid(g, g, indexing='ij')
    P = centre + U.reshape(-1, 1) * E[0] + V.reshape(-1, 1) * E[1] + z * E[2]
    f = np.vstack([F.val(P[i:i + 4000]) for i in range(0, len(P), 4000)])[:, :2].reshape(*U.shape, 2)
    out = []
    for i, k in zip(*np.nonzero(np.ones((len(g) - 1, len(g) - 1)))):
        c = f[i:i + 2, k:k + 2].reshape(4, 2)
        if c[:, 0].min() <= 0 <= c[:, 0].max() and c[:, 1].min() <= 0 <= c[:, 1].max():
            s0 = centre + (g[i] + step / 2) * E[0] + (g[k] + step / 2) * E[1] + z * E[2]
            res = newton_plane(F, s0, E[2], maxmove=1.5 * step)
            if res is not None and not any(np.linalg.norm(res[0] - o[0]) < 1e-3 for o in out):
                out.append((res[0], classify(res[2], E)))
    # winding number of the perpendicular current on the circle of the given radius
    t = np.linspace(0, 2 * np.pi, 1441)
    c = F.val(centre + radius * (np.cos(t)[:, None] * E[0] + np.sin(t)[:, None] * E[1]) + z * E[2])
    ang = np.unwrap(np.arctan2(c[:, 1], c[:, 0]))
    inside = [s for s in out if np.linalg.norm(s[0] - centre - z * E[2]) < radius]
    info = dict(z=float(z), vortices=sum(s[1] < 2 for s in inside), saddles=sum(s[1] == 2 for s in inside),
                winding=float((ang[-1] - ang[0]) / 2 / np.pi), step=step)
    info['grid_ok'] = bool(abs(info['vortices'] - info['saddles'] - info['winding']) < 0.01)
    if rho is not None:
        keep = rho(np.array([s[0] for s in inside]).reshape(-1, 3)) > rho_min if inside else []
        info['in_tail'] = int(len(inside) - np.sum(keep))
        info['tail_index'] = int(sum((1 if s[1] < 2 else -1) for s, kk in zip(inside, keep) if not kk))
        inside = [s for s, kk in zip(inside, keep) if kk]
    return inside, info


def seeds_in_vertical_plane(F, centre, phi, offset, radius, zmax, step, inbox):
    """Zeros of the perpendicular current in a plane that contains B (normal at azimuth phi, shifted by offset).
    Such a plane crosses the lines that run across the field, which the planes normal to B can miss."""
    E = F.E; n = np.cos(phi) * E[0] + np.sin(phi) * E[1]; a = np.cross(E[2], n)
    gu = np.arange(-radius - 0.37 * step, radius + step, step); gz = np.arange(-zmax - 0.37 * step, zmax + step, step)
    U, Z = np.meshgrid(gu, gz, indexing='ij')
    P = centre + offset * n + U.reshape(-1, 1) * a + Z.reshape(-1, 1) * E[2]
    f = np.vstack([F.val(P[i:i + 4000]) for i in range(0, len(P), 4000)])[:, :2].reshape(*U.shape, 2)
    lo = np.minimum(np.minimum(f[:-1, :-1], f[1:, :-1]), np.minimum(f[:-1, 1:], f[1:, 1:]))
    hi = np.maximum(np.maximum(f[:-1, :-1], f[1:, :-1]), np.maximum(f[:-1, 1:], f[1:, 1:]))
    out = []
    for i, k in zip(*np.nonzero(np.all((lo <= 0) & (hi >= 0), axis=2))):
        s0 = centre + offset * n + (gu[i] + step / 2) * a + (gz[k] + step / 2) * E[2]
        res = newton_plane(F, s0, n, maxmove=1.5 * step)
        if res is not None and inbox(res[0]) and not any(np.linalg.norm(res[0] - o) < 1e-3 for o in out):
            out.append(res[0])
    return out


def trace(F, r0, sign, known, inbox, ds0=0.05, ds_min=0.003, ds_max=0.08, nmax=4000, near=0.03):
    """Follow the line from r0 in the direction sign * tangent.  Returns the points and why it ended."""
    r = np.array(r0, float); f, G = F.jac(r)
    t = np.cross(G[0], G[1]); t = sign * t / np.linalg.norm(t)
    pts = [dict(r=r, f=f, G=G, t=t)]; ds = ds0; length = 0.0
    own = np.empty((nmax + 1, 7)); own[0] = (*r, *t, 0.0)       # this trace: position, tangent, arc length
    for _ in range(nmax):
        res = newton_plane(F, r + ds * t, t, maxmove=3 * ds)
        if res is not None:
            q, fq, Gq = res
            tq = np.cross(Gq[0], Gq[1]); nq = np.linalg.norm(tq)
            if nq > 0:
                tq = tq / nq * np.sign(tq @ t)
            if nq == 0 or tq @ t < 0.94 or abs(np.linalg.norm(q - r) - ds) > 0.5 * ds:
                res = None
        if res is None:
            ds /= 2
            if ds < ds_min:
                return pts, 'step failed'
            continue
        length += np.linalg.norm(q - r); r, t = q, tq
        pts.append(dict(r=r, f=fq, G=Gq, t=t)); own[len(pts) - 1] = (*r, *t, length)
        if not inbox(r):
            return pts, 'left region'
        if length > 4 * ds_max and np.linalg.norm(r - r0) < 0.7 * ds and t @ pts[0]['t'] > 0.5:
            return pts, 'closed'
        old = own[:len(pts) - 1]; old = old[old[:, 6] < length - 1.0]      # a circuit that does not pass through the seed
        if len(old) and np.any((np.linalg.norm(old[:, :3] - r, axis=1) < near) & (old[:, 3:6] @ t > 0.8)):
            return pts, 'joined'
        if known is not None and length > 2 * near:
            dist, k = known[0].query(r)                  # an earlier line that runs the same way; lines that only cross do not end the trace
            if dist < near and abs(known[1][k] @ t) > 0.8:
                return pts, 'joined'
        if tq @ pts[-2]['t'] > 0.995:
            ds = min(ds * 1.5, ds_max)
    return pts, 'too long'


def densify(P, spacing=0.01):
    """Points every 'spacing' along the polyline P, and the unit direction of the polyline at each."""
    out = [P[:1]]; tan = [(P[1:2] - P[:1]) if len(P) > 1 else np.zeros((1, 3))]
    for a, b in zip(P[:-1], P[1:]):
        n = max(1, int(np.ceil(np.linalg.norm(b - a) / spacing)))
        out.append(a + (b - a) * np.arange(1, n + 1)[:, None] / n); tan.append(np.tile(b - a, (n, 1)))
    tan = np.vstack(tan); return np.vstack(out), tan / np.maximum(np.linalg.norm(tan, axis=1), 1e-300)[:, None]


def analyse(J, bvec, centre, radius, zmax, rho=None, planes=(0., 0.75, -0.75, 1.5, -1.5, 2.5, -2.5, 4., -4.),
            step=0.1, rho_min=1e-4, rho_trace=1e-6, log=print, vertical=((0.31, 0.13), (1.37, -0.21), (2.43, 0.17))):
    F = Field(J, bvec); E = F.E; centre = np.asarray(centre, float)

    def inbox(r):
        d = r - centre; z = d @ E[2]
        ok = abs(z) <= zmax and np.linalg.norm(d - z * E[2]) <= radius
        return ok and (rho is None or rho(r[None])[0] > rho_trace)

    lines, infos, dense, dtan = [], [], np.empty((0, 3)), np.empty((0, 3)); tree = known = None

    def add(pts):
        nonlocal dense, dtan, tree, known
        p, t = densify(np.array([q['r'] for q in pts]))
        dense = np.vstack([dense, p]); dtan = np.vstack([dtan, t]); tree = cKDTree(dense); known = (tree, dtan)
    for z in planes:
        for st in (step, step / 2, step / 4):            # refine the grid until the index count closes
            seeds, info = seeds_in_plane(F, centre, z, radius, st, rho, rho_min)
            if info['grid_ok']:
                break
        new = 0
        for s, _ in seeds:
            if tree is not None and tree.query(s)[0] < 0.03:
                continue
            fw, e1 = trace(F, s, +1, known, inbox)
            bw, e0 = ([fw[0]], 'closed') if e1 == 'closed' else trace(F, s, -1, known, inbox)
            pts = bw[::-1] + fw[1:]
            lines.append(dict(pts=pts, ends=(e0, e1))); new += 1
            add(pts)
        info['new_lines'] = new; infos.append(info)
        log('  plane z=%5.2f: %d vortices, %d saddles (winding %.2f)%s, %d new lines, %d evaluations so far'
            % (z, info['vortices'], info['saddles'], info['winding'],
               ', %d zeros in the tail dropped' % info['in_tail'] if info.get('in_tail') else '', new, F.neval))
    for phi, offset in vertical:                         # planes containing B: lines that run across the field
        new = 0
        for s in seeds_in_vertical_plane(F, centre, phi, offset, radius, zmax, step, lambda q: inbox(q) and (rho is None or rho(q[None])[0] > rho_min)):
            if tree is not None and tree.query(s)[0] < 0.03:
                continue
            fw, e1 = trace(F, s, +1, known, inbox)
            bw, e0 = ([fw[0]], 'closed') if e1 == 'closed' else trace(F, s, -1, known, inbox)
            pts = bw[::-1] + fw[1:]
            lines.append(dict(pts=pts, ends=(e0, e1), vertical=True)); new += 1
            add(pts)
        log('  plane containing B (azimuth %.0f deg): %d new lines, %d evaluations so far' % (np.degrees(phi), new, F.neval))
    out = []
    for L in lines:
        P = np.array([p['r'] for p in L['pts']]); f = np.array([p['f'] for p in L['pts']])
        G = np.array([p['G'] for p in L['pts']]); T = np.array([p['t'] for p in L['pts']])
        kind = np.array([classify(g, E) for g in G])
        kind[np.abs(T @ E[2]) < 0.1] = 3                 # a line across the field has no type in the plane normal to B
        d = dict(r=P, kind=kind, jpar=f[:, 2], div=np.einsum('nac,ac->n', G, E), smin=np.array(
            [np.linalg.svd(g[:2], compute_uv=False)[-1] for g in G]), tilt=np.degrees(np.arccos(np.clip(abs(T @ E[2]), 0, 1))),
            ends=L['ends'], true_line=bool(np.abs(f[:, 2]).max() < 1e-3 * np.linalg.norm(G, axis=(1, 2)).mean()), zeros=[], vertical=L.get('vertical', False))
        if not d['true_line']:                       # true stagnation points: zeros of the current along B
            Pc, fc = (np.vstack([P, P[:1]]), np.append(f[:, 2], f[0, 2])) if L['ends'][1] == 'closed' else (P, f[:, 2])
            for i in np.nonzero((fc[:-1] * fc[1:] < 0) | (np.abs(fc[:-1]) < 1e-9))[0]:
                # bisection along the line, each midpoint put back on the line by the corrector: unlike a Newton
                # search for J = 0 this also works where lines cross and the Jacobian is singular
                a, b, fa = Pc[i], Pc[i + 1], fc[i]; q = a; Gq = G[i]; found = abs(fa) < 1e-9
                for _ in range(60):
                    if found or np.linalg.norm(b - a) == 0:
                        break
                    res = newton_plane(F, 0.5 * (a + b), (b - a) / np.linalg.norm(b - a), maxmove=np.linalg.norm(b - a))
                    if res is None:                  # at a crossing the corrector fails: the midpoint of the chord
                        res = (0.5 * (a + b), *F.jac(0.5 * (a + b)))
                    q, fq, Gq = res
                    found = abs(fq[2]) < 1e-10 or np.linalg.norm(b - a) < 1e-9
                    if fq[2] * fa < 0:
                        b = q
                    else:
                        a, fa = q, fq[2]
                if not found or any(np.linalg.norm(q - z['r']) < 1e-3 for z in d['zeros']):
                    continue
                ev = np.linalg.eigvals(Gq @ E.T); big = abs(ev) > 1e-4 * abs(ev).max()
                d['zeros'].append(dict(r=q, rank=int(big.sum()), signature=int(np.sign(ev.real[abs(ev.real) > 1e-4 * abs(ev).max()]).sum()),
                                       eig=ev, div=float(np.trace(Gq @ E.T))))
        out.append(d)
    # crossings of the traced lines with each seed plane, against the zeros found there on the grid
    # census in each seed plane from the crossings of ALL traced lines (finds zeros the grid missed)
    for info in infos:
        found = []
        for d in out:
            P = d['r']
            if d['ends'][1] == 'closed':
                P = np.vstack([P, P[:1]])
            zz = (P - centre) @ E[2] - info['z']
            for i in np.nonzero((zz[:-1] * zz[1:] < 0) | (zz[:-1] == 0))[0]:
                q0 = P[i] + (P[i + 1] - P[i]) * zz[i] / (zz[i] - zz[i + 1])
                res = newton_plane(F, q0, E[2], maxmove=0.2)
                if res is None:
                    continue
                q = res[0]
                if np.linalg.norm(q - centre - info['z'] * E[2]) > radius or (rho is not None and rho(q[None])[0] < rho_min):
                    continue
                if not any(np.linalg.norm(q - o[0]) < 1e-3 for o in found):
                    found.append((q, classify(res[2], E)))
        info['grid_vortices'], info['grid_saddles'] = info['vortices'], info['saddles']
        info['vortices'] = sum(k < 2 for _, k in found); info['saddles'] = sum(k == 2 for _, k in found)
        info['line_crossings'] = len(found)
        info['expected'] = info['winding'] - info.get('tail_index', 0)
        info['ok'] = bool(abs(info['vortices'] - info['saddles'] - info['expected']) < 0.01)
    return out, infos, F


# ------------------------------------------------------------------ output
def write_vtp(path, lines):
    P = np.vstack([d['r'] for d in lines]); n = [len(d['r']) for d in lines]; off = np.cumsum(n)
    arr = lambda name, v, typ='Float64': '<DataArray type="%s" Name="%s" format="ascii">%s</DataArray>\n' % (
        typ, name, ' '.join(('%d' if typ.startswith('Int') else '%.8g') % x for x in v))
    with open(path, 'w') as f:
        f.write('<?xml version="1.0"?>\n<VTKFile type="PolyData" version="0.1" byte_order="LittleEndian">\n<PolyData>\n'
                '<Piece NumberOfPoints="%d" NumberOfVerts="0" NumberOfLines="%d" NumberOfStrips="0" NumberOfPolys="0">\n'
                % (len(P), len(lines)))
        f.write('<PointData Scalars="kind">\n')
        f.write(arr('kind', np.concatenate([d['kind'] for d in lines]), 'Int32'))
        f.write(arr('line', np.concatenate([[i] * k for i, k in enumerate(n)]), 'Int32'))
        f.write(arr('true_stagnation_line', np.concatenate([[int(d['true_line'])] * k for d, k in zip(lines, n)]), 'Int32'))
        for key, name in (('jpar', 'J_along_B'), ('div', 'div_J'), ('tilt', 'tilt_deg'), ('smin', 'smallest_singular_value')):
            f.write(arr(name, np.concatenate([d[key] for d in lines])))
        f.write('</PointData>\n<Points>\n<DataArray type="Float64" NumberOfComponents="3" format="ascii">%s</DataArray>\n</Points>\n'
                % ' '.join('%.8g' % x for x in P.ravel()))
        f.write('<Lines>\n' + arr('connectivity', np.arange(len(P)), 'Int32') + arr('offsets', off, 'Int32') + '</Lines>\n')
        f.write('</Piece>\n</PolyData>\n</VTKFile>\n')


def write_points_vtp(path, lines):
    Z = [z for d in lines for z in d['zeros']]
    if not Z:
        return 0
    P = np.array([z['r'] for z in Z])
    with open(path, 'w') as f:
        f.write('<?xml version="1.0"?>\n<VTKFile type="PolyData" version="0.1" byte_order="LittleEndian">\n<PolyData>\n'
                '<Piece NumberOfPoints="%d" NumberOfVerts="%d" NumberOfLines="0" NumberOfStrips="0" NumberOfPolys="0">\n' % (len(P), len(P)))
        f.write('<PointData>\n<DataArray type="Int32" Name="rank" format="ascii">%s</DataArray>\n' % ' '.join(str(z['rank']) for z in Z))
        f.write('<DataArray type="Int32" Name="signature" format="ascii">%s</DataArray>\n</PointData>\n' % ' '.join(str(z['signature']) for z in Z))
        f.write('<Points>\n<DataArray type="Float64" NumberOfComponents="3" format="ascii">%s</DataArray>\n</Points>\n' % ' '.join('%.8g' % x for x in P.ravel()))
        f.write('<Verts>\n<DataArray type="Int32" Name="connectivity" format="ascii">%s</DataArray>\n' % ' '.join(map(str, range(len(P)))))
        f.write('<DataArray type="Int32" Name="offsets" format="ascii">%s</DataArray>\n</Verts>\n</Piece>\n</PolyData>\n</VTKFile>\n' % ' '.join(map(str, range(1, len(P) + 1))))
    return len(P)


def write_cml(path, symbols, coords):
    with open(path, 'w') as f:
        f.write('<?xml version="1.0"?>\n<molecule xmlns="http://www.xml-cml.org/schema">\n <atomArray>\n')
        for i, (s, c) in enumerate(zip(symbols, coords)):
            f.write('  <atom id="a%d" elementType="%s" x3="%.8f" y3="%.8f" z3="%.8f"/>\n' % (i + 1, s, *c))
        f.write(' </atomArray>\n</molecule>\n')


def summary(lines, infos, centre, E, F, unit='nA/T/bohr^2'):
    s = []
    s.append('Planes normal to B (height z along B). Zeros of the perpendicular current where the traced lines cross the plane;')
    s.append('vortices - saddles must equal the winding number of the current on the boundary circle (less the index of dropped tail zeros):')
    for i in infos:
        s.append('  z=%5.2f  vortices %2d  saddles %2d  difference %2d  expected %5.2f  %s  (grid search alone, step %.3f: %d, %d)%s'
                 % (i['z'], i['vortices'], i['saddles'], i['vortices'] - i['saddles'], i['expected'],
                    'OK' if i['ok'] else 'MISMATCH: lines are missing', i['step'], i['grid_vortices'], i['grid_saddles'],
                    '  (%d zeros in the density tail dropped)' % i['in_tail'] if i.get('in_tail') else ''))
    s.append('\n%d lines, %d evaluations of J' % (len(lines), F.neval))
    s.append('line  points  length  ends                      z range        types (points)                     max|J_par|  max|div J|  true line')
    for n, d in enumerate(lines):
        z = (d['r'] - centre) @ E[2]; L = np.linalg.norm(np.diff(d['r'], axis=0), axis=1).sum()
        ty = ', '.join('%s %d' % (KINDS[k].replace(' vortex', '').replace(' (line across B)', ''), np.sum(d['kind'] == k)) for k in range(4) if np.any(d['kind'] == k))
        s.append('%4d  %6d  %6.2f  %-24s  %6.2f %6.2f  %-34s %9.2e  %9.2e   %s' % (n, len(d['r']), L, ' / '.join(d['ends']), z.min(), z.max(),
                                                                                  ty, abs(d['jpar']).max(), abs(d['div']).max(), ('yes' if d['true_line'] else 'no') + ('   found from a plane containing B' if d.get('vertical') else '')))
    s.append('\nTrue stagnation points on lines that are not true stagnation lines (position relative to the centre, in the field frame e1, e2, B):')
    for n, d in enumerate(lines):
        for zr in d['zeros']:
            s.append('  line %2d  (%7.3f %7.3f %7.3f)  (rank, signature) = (%d, %+d)  eigenvalues %s  div J %.1e'
                     % (n, *((zr['r'] - centre) @ E.T), zr['rank'], zr['signature'], np.array2string(zr['eig'], precision=3), zr['div']))
    return '\n'.join(s)


# ------------------------------------------------------------------ analytic tests
def selftest():
    ok = True
    # 1. one straight vortex, tilted by 20 degrees against B = z
    a = np.radians(20); ax = np.array([np.sin(a), 0, np.cos(a)])
    J = lambda r: np.cross(ax, np.atleast_2d(r))
    L, I, F = analyse(J, [0, 0, 1], [0, 0, 0], 3., 2., planes=(0., 1.), log=lambda *a: None)
    # J_perp = 0 where (ax x r) is along z: the line r = s (cos a ... ) in the xz plane; J_par = ax_x * y - ... check tilt
    t = L[0]['tilt']; print('tilted vortex: %d line(s), tilt %.2f..%.2f deg, kinds %s, max|J_par| %.1e' % (len(L), t.min(), t.max(), set(L[0]['kind']), abs(L[0]['jpar']).max()))
    ok &= len(L) == 1 and set(L[0]['kind']) == {1}
    # 2. Hill's spherical vortex (axis z), field along x: a true stagnation ring (rho = 1/sqrt2, z = 0), and the
    #    ellipse 2 x^2 + z^2 = 1 in the plane y = 0, on which J = 0 only at (+-1/sqrt2, 0, 0) and (0, 0, +-1)
    def hill(r):
        r = np.atleast_2d(r); x, y, z = r.T
        return np.column_stack([x * z, y * z, 1 - 2 * (x * x + y * y) - z * z])
    L, I, F = analyse(hill, [1, 0, 0], [0, 0, 0], 1.6, 1.6, planes=(0., 0.3, -0.3), step=0.1, log=lambda *a: None)
    for d in L:
        P = d['r']; ring = np.abs(P[:, 2]).max() < 1e-6; ell = np.abs(P[:, 1]).max() < 1e-6
        err = np.abs(np.hypot(P[:, 0], P[:, 1]) - 2 ** -0.5).max() if ring else np.abs(2 * P[:, 0] ** 2 + P[:, 2] ** 2 - 1).max() if ell else np.nan
        print('Hill vortex: line of %4d points, ends %s, %s, deviation from the exact curve %.1e, true line %s, zeros %s'
              % (len(P), d['ends'], 'ring' if ring else 'ellipse' if ell else 'other', err, d['true_line'],
                 [tuple(np.round(z['r'], 4)) + ((z['rank'], z['signature']),) for z in d['zeros']]))
        ok &= err < 1e-8
    print('Hill vortex planes:', [(i['z'], i['vortices'], i['saddles'], round(i['winding'], 2), i['line_crossings']) for i in I])
    print('selftest', 'passed' if ok else 'FAILED')
    return ok


# ------------------------------------------------------------------ molecules
DIATOMICS = {'H2': 0.74, 'Li2': 2.67, 'Be2': 2.48, 'C2': 1.25, 'N2': 1.09, 'F2': 1.40, 'P2': 1.89, 'Cl2': 2.02}   # bond lengths in angstrom


def molecule(name):
    A = 1 / 0.529177210903
    if name == 'benzene':
        return [('C', 1.39 * A * np.cos(k * np.pi / 3), 1.39 * A * np.sin(k * np.pi / 3), 0.) for k in range(6)] + \
               [('H', 2.48 * A * np.cos(k * np.pi / 3), 2.48 * A * np.sin(k * np.pi / 3), 0.) for k in range(6)], (0, 0, 1)
    if name == 'LiH':                                # bond along x, field along z
        return [('Li', -0.5 * 1.5957 * A, 0., 0.), ('H', 0.5 * 1.5957 * A, 0., 0.)], (0, 0, 1)
    if name in DIATOMICS:                            # homonuclear, bond along x, field along z
        R = DIATOMICS[name] * A
        return [(name[:-1], -0.5 * R, 0., 0.), (name[:-1], 0.5 * R, 0., 0.)], (0, 0, 1)
    d = json.load(open(Path(__file__).resolve().parent / 'core_lines.json'))[name]     # planar HF/def2-SVP geometries
    return [tuple(a) for a in d['atoms']], (0, 0, 1)


def current(atoms, basis, xc='PBE0'):
    from pyscf import gto, dft
    import xdens2c as x
    mol = gto.M(atom=[(a[0], a[1:]) for a in atoms], unit='B', basis=basis, verbose=0)
    mf = dft.RKS(mol); mf.xc = xc; mf.grids.level = 3; mf.conv_tol = 1e-10; mf.kernel()
    p1 = np.asarray(x.p2g.perturbed_densities(mf, x.p2g.solve_giao_response(mf)))
    p = np.zeros((4, 4, mol.nao, mol.nao), complex); dm = mf.make_rdm1(); p[0, 0] = dm; p[1:, 0] = 1j * p1
    c = np.zeros((mol.nao, 3))
    for ia, (_, _, i, j) in enumerate(mol.aoslice_by_atom()):
        c[i:j] = mol.atom_coord(ia)

    def tensor(q):
        q = np.atleast_2d(q); phi = mol.eval_gto('GTOval_sph_deriv1', q)
        return x.tensor_from_matrices(phi[0], phi[1:], q, p, c) * 28.179409

    def rho(q):
        phi = mol.eval_gto('GTOval_sph', np.atleast_2d(q)); return np.einsum('pk,kl,pl->p', phi, dm, phi)
    return mol, tensor, rho


if __name__ == '__main__':
    if sys.argv[1] == 'selftest':
        sys.exit(0 if selftest() else 1)
    name, basis, GIMIC, PROP, OUT = sys.argv[1:6]
    os.environ['PYSCF_EXT_PATH'] = PROP
    import pyscf
    pyscf.__path__.append(PROP + '/pyscf'); sys.path.insert(0, GIMIC + '/tools/pyscf2gimic')
    OUT = Path(OUT) / name; OUT.mkdir(parents=True, exist_ok=True)
    atoms, b = molecule(name); t0 = time.time()
    XC = sys.argv[6] if len(sys.argv) > 6 else 'PBE0'
    mol, tensor, rho = current(atoms, basis, XC); b = np.asarray(b, float)
    J = lambda q: tensor(q) @ b
    X = mol.atom_coords(); heavy = [i for i in range(mol.natm) if mol.atom_symbol(i) != 'H'] if name != 'LiH' and name not in DIATOMICS else [0, 1]
    centre = X[heavy].mean(0); radius = np.linalg.norm(X - centre, axis=1).max() + 3.5
    print(name, basis, 'nao', mol.nao, 'SCF and response %.0f s' % (time.time() - t0), 'radius %.2f' % radius, flush=True)
    lines, infos, F = analyse(J, b, centre, radius, zmax=6.0, rho=rho, log=lambda s: print(s, flush=True))
    txt = '%s, %s/%s, London orbitals, B along (%g %g %g); bohr, nA/T per bohr^2\n' % (name, XC, basis, *b) + summary(lines, infos, centre, F.E, F)
    print(txt); print('time %.0f s' % (time.time() - t0))
    open(OUT / 'stagnation.txt', 'w').write(txt + '\n')
    write_vtp(OUT / 'stagnation.vtp', lines); write_points_vtp(OUT / 'stagnation_points.vtp', lines)
    write_cml(OUT / 'mol-bohr.cml', [mol.atom_symbol(i) for i in range(mol.natm)], X)
    np.savez(OUT / 'lines.npz', centre=centre, E=F.E, atoms=X, symbols=[mol.atom_symbol(i) for i in range(mol.natm)],
             **{'%s_%d' % (k, n): d[k] for n, d in enumerate(lines) for k in ('r', 'kind', 'jpar')},
             zeros=np.array([z['r'] for d in lines for z in d['zeros']]).reshape(-1, 3))
