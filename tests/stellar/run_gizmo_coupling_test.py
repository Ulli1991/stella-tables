#!/usr/bin/env python3
"""Compile and run GIZMO's stellar-table, single-star radiation, 27-element slot, and H- band headers
against the built stellar_tables_unified.hdf5 and stellar_wind_cumulative.hdf5.

  run_gizmo_coupling_test.py GIZMO_SRC BUILD_DIR [WORK_DIR]

Supports both gku_stella_dev (src/galaxy_sf/stellar_evolution_tables.h + single_star_luminosity_functions.h)
and stella_dev (galaxy_sf/resolvedism_stellar_tables.h). Staging uses Python h5py -> flat binary so only a
standard C++17 compiler (c++/g++/clang++) is required (no libhdf5 or MPI needed). Nothing is written to GIZMO_SRC.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
import numpy as np
try:
    import h5py
except ImportError:
    h5py = None

HERE = os.path.dirname(os.path.abspath(__file__))
IA_FDEAD_NT = 96
IA_LOGT_MIN, IA_LOGT_MAX = 6.5, 10.3


def _compute_ia_fdead(f):
    """Mirror stellar_ia_fdead_init (Kroupa 0.08..350 Msun, NM=400, 15 Z x 96 log_t) for staging."""
    log_Z = f['log_Z'][()]
    log_M = f['log_M_init'][()]
    lt = f['lifetime_yr'][()]
    tpms = f['t_PMS'][()]
    rt = f['remnant_type'][()]
    nz, nm = lt.shape
    NM = 800
    lmin, lmax = np.log10(0.08), np.log10(350.0)
    dl = (lmax - lmin) / NM
    lMs = lmin + (np.arange(NM) + 0.5) * dl
    Ms = 10.0 ** lMs
    w = np.where(Ms < 0.5, 2.0 * Ms ** -0.3, Ms ** -1.3) * Ms * dl * np.log(10.0)
    wtot = w.sum()
    out = np.zeros((nz, IA_FDEAD_NT), dtype=np.float64)
    ts = 10.0 ** np.linspace(IA_LOGT_MIN, IA_LOGT_MAX, IA_FDEAD_NT)
    for iz in range(nz):
        im = np.clip(np.searchsorted(log_M, lMs) - 1, 0, nm - 2)
        fm = np.clip((lMs - log_M[im]) / (log_M[im + 1] - log_M[im]), 0.0, 1.0)
        im_near = np.where(fm > 0.5, im + 1, im)
        is_wd = rt[iz, im_near] == 0
        tdie = (1.0 - fm) * (tpms[iz, im] + lt[iz, im]) + fm * (tpms[iz, im + 1] + lt[iz, im + 1])
        for it, t in enumerate(ts):
            out[iz, it] = w[is_wd & (tdie > 0) & (tdie <= t)].sum() / wtot
    return out


def stage_binary(build_dir, out_bin):
    tu = os.path.join(build_dir, 'stellar_tables_unified.hdf5')
    tw = os.path.join(build_dir, 'stellar_wind_cumulative.hdf5')
    with h5py.File(tu, 'r') as f, h5py.File(tw, 'r') as w, open(out_bin, 'wb') as out:
        out.write(b'STBL9A68')
        ia_fdead = _compute_ia_fdead(f)
        ia = f['type_ia_yields'][()].astype(np.float64)
        if ia.ndim == 1:
            ia = np.broadcast_to(ia[None, :], (len(f['log_Z']), len(ia))).copy()
        wt = w['elem_ej_wind_total'][()].astype(np.float64) if 'elem_ej_wind_total' in w else w['elem_ej_wind_cumulative'][:, :, -1, :].astype(np.float64)

        for arr in (
            f['log_Z'][()], f['log_M_init'][()], f['log_age_yr'][()], f['M_init'][()],
            f['lifetime_yr'][()], f['remnant_mass'][()], f['t_PMS'][()], f['M_preSN'][()],
        ):
            out.write(np.ascontiguousarray(arr, dtype='<f8').tobytes())
        out.write(np.ascontiguousarray(f['remnant_type'][()], dtype='<i4').tobytes())
        for arr in (f['elem_ej_SN_mass'][()], f['elem_ej_AGB_mass'][()], wt, ia, ia_fdead):
            out.write(np.ascontiguousarray(arr, dtype='<f8').tobytes())
        for name in (
            'v_wind', 'log_L_LW', 'log_L_FUV_total', 'log_L_FUV_M1', 'log_L_NUV', 'log_L_OPT_NIR',
            'log_L_bol', 'log_Q_ion', 'log_L_ion_tot', 'log_L_ion_H0', 'log_L_ion_He0',
            'log_L_ion_He1', 'log_L_ion_He2', 'log_Q_ion_H0', 'surface_abundances',
        ):
            out.write(np.ascontiguousarray(f[name][()], dtype='<f4').tobytes())
        out.write(np.ascontiguousarray(w['elem_ej_wind_cumulative'][()], dtype='<f4').tobytes())


def run_gku_modes(groot, staged, work_dir, cxx):
    inc = os.path.join(work_dir, 'inc')
    for sub in ('galaxy_sf', 'cooling/sgchem', 'gravity'):
        os.makedirs(os.path.join(inc, sub), exist_ok=True)
    for fn in ('stellar_evolution_tables.h', 'single_star_luminosity_functions.h', 'stellar_solar_abundances.h'):
        shutil.copy(os.path.join(groot, 'galaxy_sf', fn), os.path.join(inc, 'galaxy_sf', fn))
    shutil.copy(os.path.join(groot, 'cooling', 'sgchem', 'sgchem_hminus_bands.h'),
                os.path.join(inc, 'cooling', 'sgchem', 'sgchem_hminus_bands.h'))
    # Empty stub for ../gravity/cosmology_functions.h (evaluate_time_since_t_initial_in_Gyr defined in harness)
    open(os.path.join(inc, 'gravity', 'cosmology_functions.h'), 'w').write('/* stub */\n')

    ok = True
    src_cc = os.path.join(HERE, 'test_gizmo_stellar_cxx.cc')
    for mode_name, extra_flags in (
        ('Mode A (TreeCol + 4-bin He PI + Winds ON)', []),
        ('Mode B (M1 RT 4-bin + RSOL + Winds OFF)', ['-DTEST_MODE_M1_NOWINDS']),
    ):
        print('  -- %s' % mode_name)
        exe = os.path.join(work_dir, 'test_gizmo_' + ('m1' if extra_flags else 'treecol'))
        cmd = [cxx, '-std=c++17', '-O2', '-Wall', '-Wextra', '-I' + inc] + extra_flags + [src_cc, '-o', exe]
        r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        if r.returncode != 0:
            print(r.stdout)
            return False
        r2 = subprocess.run([exe, staged], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        print(r2.stdout, end='')
        ok &= (r2.returncode == 0)
    return ok


def run_stella_dev_header_checks(groot, build_dir, work_dir, cxx):
    """Compile stella_dev's resolvedism_stellar_tables.h + sgchem_hminus_bands.h and check schema/enum/slot invariants."""
    if h5py is not None and build_dir and os.path.exists(os.path.join(build_dir, 'stellar_tables_unified.hdf5')):
        with h5py.File(os.path.join(build_dir, 'stellar_tables_unified.hdf5'), 'r') as f:
            elems = [e.decode() if isinstance(e, bytes) else str(e) for e in f['elements'][()]]
            nz, nm, nage = len(f['log_Z']), len(f['log_M_init']), len(f['log_age_yr'])
    else:
        elems = ['H', 'He', 'C', 'N', 'O', 'F', 'Ne', 'Na', 'Mg', 'Al', 'Si', 'P', 'S', 'Cl', 'Ar', 'K',
                 'Ca', 'Sc', 'Ti', 'V', 'Cr', 'Mn', 'Fe', 'Co', 'Ni', 'Cu', 'Zn']
        nz, nm, nage = 15, 110, 768
    inc = os.path.join(work_dir, 'inc_stella')
    os.makedirs(os.path.join(inc, 'galaxy_sf'), exist_ok=True)
    os.makedirs(os.path.join(inc, 'cooling', 'sgchem'), exist_ok=True)
    shutil.copy(os.path.join(groot, 'galaxy_sf', 'resolvedism_stellar_tables.h'),
                os.path.join(inc, 'galaxy_sf', 'resolvedism_stellar_tables.h'))
    hm_path = os.path.join(groot, 'cooling', 'sgchem', 'sgchem_hminus_bands.h')
    has_hm = os.path.exists(hm_path)
    if has_hm:
        shutil.copy(hm_path, os.path.join(inc, 'cooling', 'sgchem', 'sgchem_hminus_bands.h'))

    cc = os.path.join(work_dir, 'check_stella_dev.cc')
    elem_checks = '\n'.join('    if (ELEM_%s != %d) return 3;' % (e, i) for i, e in enumerate(elems))
    with open(cc, 'w') as fh:
        fh.write('''#define GALSF_RESOLVEDISM_STELLAR_TABLES 1
#define GALSF_RESOLVEDISM_METALS_INDIVIDUAL 1
#ifndef KOKKOS_INLINE_FUNCTION
#define KOKKOS_INLINE_FUNCTION inline
#endif
#include <cmath>
#include <cstdio>
#include "galaxy_sf/resolvedism_stellar_tables.h"
%s
int main() {
    if (STBL_NZ != %d || STBL_NM != %d || STBL_NAGE != %d || STBL_NELEM != %d) return 2;
%s
    if (MET_OF(ELEM_H) != 1 || MET_OF(ELEM_Zn) != 27) return 4;
    double zsum = 0, tot = 0;
    for (int k = 0; k < STBL_NELEM; k++) { tot += resolvedism_solar_massfrac[k]; if (k >= 2) zsum += resolvedism_solar_massfrac[k]; }
    if (std::fabs(tot - 1.0) > 1e-12 || std::fabs(zsum - 0.014) > 1e-12) return 5;
%s
    std::printf("  [PASS] stella_dev resolvedism_stellar_tables.h grid (%%d x %%d x %%d x %%d), 27-elem enum, MET_OF(1..27), solar Z=0.014\\n",
                STBL_NZ, STBL_NM, STBL_NAGE, STBL_NELEM);
    return 0;
}
''' % (
            '#include "cooling/sgchem/sgchem_hminus_bands.h"' if has_hm else '',
            nz, nm, nage, len(elems), elem_checks,
            '    if (!(sgchem_hminus_rate_from_bands(1e-13, 2e-14, 5.257e-14) > 0)) return 6;' if has_hm else '',
        ))
    exe = os.path.join(work_dir, 'check_stella_dev')
    r = subprocess.run([cxx, '-std=c++17', '-O2', '-Wall', '-I' + inc, cc, '-o', exe],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    if r.returncode != 0:
        print(r.stdout)
        return False
    r2 = subprocess.run([exe], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    print(r2.stdout, end='')
    return r2.returncode == 0


def check_reader_schema_status(groot):
    """Report whether the target GIZMO tree's C++ HDF5 loader has been updated for 9a6847e's 2D type_ia_yields & elem_ej_wind_total."""
    for rel in ('galaxy_sf/stellar_evolution_tables.cc', 'galaxy_sf/resolvedism_stellar_tables.cc'):
        p = os.path.join(groot, rel)
        if os.path.exists(p):
            txt = open(p).read()
            has_wt = 'elem_ej_wind_total' in txt
            has_2d_ia = bool(re.search(r'type_ia_yields.*STBL_NZ\s*\*\s*STBL_NELEM|n2d_ia', txt))
            status = 'READY (9a6847e 2D Ia + elem_ej_wind_total)' if (has_wt and has_2d_ia) else \
                     'PRE-9a6847e (needs 2D type_ia_yields[STBL_NZ*STBL_NELEM] + elem_ej_wind_total reader update before bumping pin)'
            print('  [SCHEMA] %s: %s' % (rel, status))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('gizmo', nargs='?')
    ap.add_argument('build', nargs='?')
    ap.add_argument('work', nargs='?')
    ap.add_argument('--stage-only', help='stage HDF5 tables into flat binary path and exit')
    ap.add_argument('--staged', help='use pre-staged flat binary instead of reading HDF5 via h5py')
    a = ap.parse_args()

    if a.stage_only:
        if h5py is None:
            sys.exit('h5py required for --stage-only')
        stage_binary(os.path.abspath(a.gizmo), os.path.abspath(a.stage_only))
        print('staged binary:', os.path.abspath(a.stage_only))
        sys.exit(0)

    src = os.path.abspath(a.gizmo)
    build = os.path.abspath(a.build) if a.build else ''
    work = os.path.abspath(a.work) if a.work else tempfile.mkdtemp(prefix='gizmo_stellar_')
    os.makedirs(work, exist_ok=True)
    cxx_cand = os.environ.get('CXX') or shutil.which('g++') or shutil.which('c++')
    if not cxx_cand or shutil.which(cxx_cand) is None:
        print('  [SKIP] no C++ compiler (g++/c++) in environment; run natively with host clang++/g++')
        sys.exit(0)

    groot = os.path.join(src, 'src') if os.path.isdir(os.path.join(src, 'src', 'galaxy_sf')) else src
    check_reader_schema_status(groot)
    if os.path.exists(os.path.join(groot, 'galaxy_sf', 'stellar_evolution_tables.h')):
        staged = os.path.abspath(a.staged) if a.staged else os.path.join(work, 'tables_staged.bin')
        if not a.staged:
            if h5py is None:
                sys.exit('h5py required unless --staged is given')
            stage_binary(build, staged)
        ok = run_gku_modes(groot, staged, work, cxx_cand)
    elif os.path.exists(os.path.join(groot, 'galaxy_sf', 'resolvedism_stellar_tables.h')):
        ok = run_stella_dev_header_checks(groot, build, work, cxx_cand)
    else:
        print('FAIL: no stellar tables header found in ' + src)
        ok = False
    print('GIZMO stellar coupling test:', 'PASS' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
