/* Standalone C++17 coupling harness for GIZMO's single-star stellar-evolution table & radiation headers
 * against freshly built stella-tables HDF5 outputs (staged into a flat binary file by run_gizmo_coupling_test.py
 * so no libhdf5 or MPI library is required on macOS/Linux).
 *
 * Modes compiled from this single TU:
 *   Mode A (default): TreeCol + Winds ON  (-DTEST_MODE_TREECOL -DGALSF_RESOLVEDISM_WINDS -DGALSF_SINGLE_STARS_WINDS)
 *   Mode B:           M1 RT   + Winds OFF (-DTEST_MODE_M1_NOWINDS)
 */
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <type_traits>
#include <vector>

#ifndef KOKKOS_INLINE_FUNCTION
#define KOKKOS_INLINE_FUNCTION inline
#endif
#define DMIN(a, b) (((a) < (b)) ? (a) : (b))
#define DMAX(a, b) (((a) > (b)) ? (a) : (b))

/* Support both pre-rename (GALSF_SINGLE_STARS_*) and post-rename (GALSF_RESOLVEDISM_*) GIZMO headers */
#define GALSF_SINGLE_STARS_EVOLUTION_TABLES 1
#define GALSF_RESOLVEDISM_STELLAR_TABLES 1
#define GALSF_SINGLE_STARS_FROM_IMF 1
#define GALSF_RESOLVEDISM 1
#define GALSF_RESOLVEDISM_SAMPLE_IMF 1
#define GALSF_SINGLE_STARS_TYPE_IA 1
#define GALSF_RESOLVEDISM_TYPE_IA 1
#define GALSF_SINGLE_STARS_ELEMENT_ABUNDANCE_BLOCK 1
#define GALSF_RESOLVEDISM_ELEMENT_ABUNDANCE_BLOCK 1
#define TREECOL_SHELLS_ION_HELIUM 1
#define TREECOL_SHELLS_ION_NBANDS 4

#ifdef TEST_MODE_M1_NOWINDS
#undef GALSF_SINGLE_STARS_WINDS
#undef GALSF_RESOLVEDISM_WINDS
#define GALSF_SINGLE_STARS_RT_TABLE_BANDS 1
#define GALSF_RESOLVEDISM_RT_TABLE_BANDS 1
#define RT_OPTICAL_NIR 1
#define RT_CHEM_PHOTOION 2
#define RT_PHOTOION_MULTIFREQUENCY 1
#else
#define GALSF_SINGLE_STARS_WINDS 1
#define GALSF_RESOLVEDISM_WINDS 1
#define GALSF_RESOLVEDISM_TREECOL_PIXELS_STELLAR_BAND_FLUXES 1
#define GALSF_RESOLVEDISM_TREECOL_PIXELS_RADIAL_SHELLS_PHOTOION 1
#endif

typedef double MyFloat;
#define NUM_METAL_SPECIES 27
#define METALS_EXTRA_PASSIVE_SPECIES 16
#define METALS_EXTRA_PASSIVE_SPECIES_OFFSET (NUM_METAL_SPECIES - METALS_EXTRA_PASSIVE_SPECIES)

/* CGS & code unit constants matching GIZMO */
#define ELECTRONVOLT_IN_ERGS 1.602176634e-12
#define GRAVITY_G_CGS 6.67430e-8
#define SECONDS_PER_YEAR 3.15576e7
#define UNIT_LUM_IN_CGS 1.0e40
#define UNIT_DENSITY_IN_CGS 6.76991e-22
#define C_LIGHT_CODE 3.0e5
#define C_LIGHT_CODE_REDUCED 3.0e2

enum {
    SINGLE_STAR_BAND_PE = 0,
    SINGLE_STAR_BAND_LW,
    SINGLE_STAR_BAND_68,
    SINGLE_STAR_BAND_NUV,
    SINGLE_STAR_BAND_OPT,
    SINGLE_STAR_BAND_ION_H0,
    SINGLE_STAR_BAND_ION_HE0,
    SINGLE_STAR_BAND_ION_HE1,
    SINGLE_STAR_BAND_ION_HE2,
    SINGLE_STAR_BAND_Q,
    SINGLE_STAR_NBANDS
};

enum {
    RT_FREQ_BIN_H0 = 0,
    RT_FREQ_BIN_He0,
    RT_FREQ_BIN_He1,
    RT_FREQ_BIN_He2,
    RT_FREQ_BIN_PHOTOELECTRIC,
    RT_FREQ_BIN_LYMAN_WERNER,
    RT_FREQ_BIN_NUV,
    RT_FREQ_BIN_OPTICAL_NIR,
    RT_FREQ_BIN_GENERIC_USER_FREQ,
    RT_FREQ_BIN_ION_ENERGY,
    RT_FREQ_BIN_ION_PHOTONS = RT_FREQ_BIN_ION_ENERGY + 1,
    N_RT_FREQ_BINS = RT_FREQ_BIN_ION_ENERGY + 8
};

struct stub_global_data {
    double Time;
    double IMFSampleStellarMassCut;
    double rt_nu_eff_eV[N_RT_FREQ_BINS];
};
static stub_global_data All;

struct particle_data {
    int StarIdx;
    double StellarAge;
};

/* Satisfy ../gravity/cosmology_functions.h included by single_star_luminosity_functions.h */
inline double evaluate_time_since_t_initial_in_Gyr(double t_birth_Gyr) { return All.Time - t_birth_Gyr; }

#include "galaxy_sf/stellar_evolution_tables.h"
#include "galaxy_sf/single_star_luminosity_functions.h"
#include "galaxy_sf/stellar_solar_abundances.h"
#include "cooling/sgchem/sgchem_hminus_bands.h"

/* SFINAE detection for upgraded 9a6847e reader fields (elem_ej_wind_total + stbl_wind_cumulative + 2D Ia) */
template <typename V, typename = void>
struct has_wind_total_member : std::false_type {};
template <typename V>
struct has_wind_total_member<V, std::void_t<decltype(std::declval<V>().elem_ej_wind_total)>> : std::true_type {};

template <typename V>
inline void attach_wind_total(V &view, const double *wt)
{
    if constexpr (has_wind_total_member<V>::value) {
        view.elem_ej_wind_total = wt;
    } else {
        (void)view;
        (void)wt;
    }
}

struct StagedData {
    std::vector<double> log_Z, log_M, log_age, M_init, lifetime_yr, remnant_mass, t_PMS, M_preSN;
    std::vector<int> remnant_type;
    std::vector<double> elem_ej_SN_mass, elem_ej_AGB_mass, elem_ej_wind_total, type_ia_yields, ia_fdead;
    std::vector<float> v_wind, log_L_LW, log_L_FUV_total, log_L_FUV_M1, log_L_NUV, log_L_OPT_NIR, log_L_bol;
    std::vector<float> log_Q_ion, log_L_ion_tot, log_L_ion_H0, log_L_ion_He0, log_L_ion_He1, log_L_ion_He2, log_Q_ion_H0;
    std::vector<float> surface_abundances, elem_ej_wind_cumulative;
};

template <typename T>
static void read_vec(FILE *f, std::vector<T> &v, size_t n)
{
    v.resize(n);
    if (std::fread(v.data(), sizeof(T), n, f) != n) {
        std::fprintf(stderr, "FATAL: short read (%zu items)\n", n);
        std::exit(2);
    }
}

static void load_staged(const char *path, StagedData &S, StellarTablesView &V)
{
    FILE *f = std::fopen(path, "rb");
    if (!f) {
        std::fprintf(stderr, "FATAL: cannot open %s\n", path);
        std::exit(2);
    }
    char magic[8];
    if (std::fread(magic, 1, 8, f) != 8 || std::memcmp(magic, "STBL9A68", 8) != 0) {
        std::fprintf(stderr, "FATAL: bad magic in %s\n", path);
        std::exit(2);
    }
    const size_t n2d = (size_t)STBL_NZ * STBL_NM;
    const size_t n3d = n2d * STBL_NAGE;
    const size_t n4d = n3d * STBL_NELEM;

    read_vec(f, S.log_Z, STBL_NZ);
    read_vec(f, S.log_M, STBL_NM);
    read_vec(f, S.log_age, STBL_NAGE);
    read_vec(f, S.M_init, STBL_NM);
    read_vec(f, S.lifetime_yr, n2d);
    read_vec(f, S.remnant_mass, n2d);
    read_vec(f, S.t_PMS, n2d);
    read_vec(f, S.M_preSN, n2d);
    read_vec(f, S.remnant_type, n2d);
    read_vec(f, S.elem_ej_SN_mass, n2d * STBL_NELEM);
    read_vec(f, S.elem_ej_AGB_mass, n2d * STBL_NELEM);
    read_vec(f, S.elem_ej_wind_total, n2d * STBL_NELEM);
    read_vec(f, S.type_ia_yields, (size_t)STBL_NZ * STBL_NELEM);
    read_vec(f, S.ia_fdead, (size_t)STBL_NZ * IA_FDEAD_NT);

    read_vec(f, S.v_wind, n3d);
    read_vec(f, S.log_L_LW, n3d);
    read_vec(f, S.log_L_FUV_total, n3d);
    read_vec(f, S.log_L_FUV_M1, n3d);
    read_vec(f, S.log_L_NUV, n3d);
    read_vec(f, S.log_L_OPT_NIR, n3d);
    read_vec(f, S.log_L_bol, n3d);
    read_vec(f, S.log_Q_ion, n3d);
    read_vec(f, S.log_L_ion_tot, n3d);
    read_vec(f, S.log_L_ion_H0, n3d);
    read_vec(f, S.log_L_ion_He0, n3d);
    read_vec(f, S.log_L_ion_He1, n3d);
    read_vec(f, S.log_L_ion_He2, n3d);
    read_vec(f, S.log_Q_ion_H0, n3d);
    read_vec(f, S.surface_abundances, n4d);
    read_vec(f, S.elem_ej_wind_cumulative, n4d);
    std::fclose(f);

    std::memset(&V, 0, sizeof(V));
    V.log_Z = S.log_Z.data();
    V.log_M = S.log_M.data();
    V.log_age = S.log_age.data();
    V.lifetime_yr = S.lifetime_yr.data();
    V.remnant_mass = S.remnant_mass.data();
    V.t_PMS = S.t_PMS.data();
    V.remnant_type = S.remnant_type.data();
    V.elem_ej_SN_mass = S.elem_ej_SN_mass.data();
    V.elem_ej_AGB_mass = S.elem_ej_AGB_mass.data();
    V.type_ia_yields = S.type_ia_yields.data();
    V.ia_fdead = S.ia_fdead.data();
    V.v_wind = S.v_wind.data();
    V.log_L_LW = S.log_L_LW.data();
    V.log_L_FUV_total = S.log_L_FUV_total.data();
    V.log_L_FUV_M1 = S.log_L_FUV_M1.data();
    V.log_L_NUV = S.log_L_NUV.data();
    V.log_L_OPT_NIR = S.log_L_OPT_NIR.data();
    V.log_L_bol = S.log_L_bol.data();
    V.log_Q_ion = S.log_Q_ion.data();
    V.log_L_ion_tot = S.log_L_ion_tot.data();
    V.log_L_ion_H0 = S.log_L_ion_H0.data();
    V.log_L_ion_He0 = S.log_L_ion_He0.data();
    V.log_L_ion_He1 = S.log_L_ion_He1.data();
    V.log_L_ion_He2 = S.log_L_ion_He2.data();
    V.log_Q_ion_H0 = S.log_Q_ion_H0.data();
    V.surface_abundances = S.surface_abundances.data();
    V.elem_ej_wind_cumulative = S.elem_ej_wind_cumulative.data();
    attach_wind_total(V, S.elem_ej_wind_total.data());
}

static int g_fails = 0;
static void check(bool ok, const char *label, const char *detail)
{
    std::printf("  [%s] %s: %s\n", ok ? "PASS" : "FAIL", label, detail);
    if (!ok) g_fails++;
}

int main(int argc, char **argv)
{
    if (argc < 2) return 2;
    StagedData S;
    StellarTablesView T;
    load_staged(argv[1], S, T);

    All.IMFSampleStellarMassCut = 0.0;
    for (int b = 0; b < N_RT_FREQ_BINS; b++) All.rt_nu_eff_eV[b] = 20.0;

    char msg[256];

    /* 1. Grid-node exactness across all 15 x 110 = 1650 (Z, M) nodes */
    {
        double worst = 0.0;
        for (int iz = 0; iz < STBL_NZ; iz++) {
            for (int im = 0; im < STBL_NM; im++) {
                const int idx = STBL_IDX2(iz, im);
                const double lm = S.log_M[im], lz = S.log_Z[iz];
                worst = std::max(worst, std::fabs(stbl_interp2d(T, T.lifetime_yr, lm, lz) - S.lifetime_yr[idx]));
                worst = std::max(worst, std::fabs(stbl_interp2d_rt_aware(T, T.remnant_mass, lm, lz, -1) - S.remnant_mass[idx]));
                worst = std::max(worst, std::fabs((double)(stbl_remnant_type(T, lm, lz) - S.remnant_type[idx])));
                for (int k = 0; k < STBL_NELEM; k++) {
                    worst = std::max(worst, std::fabs(stbl_interp2d_rt_aware(T, T.elem_ej_SN_mass, lm, lz, k) - S.elem_ej_SN_mass[idx * STBL_NELEM + k]));
                }
            }
        }
        std::snprintf(msg, sizeof(msg), "1650 grid nodes, max abs diff = %.2e", worst);
        check(worst == 0.0, "grid_node_roundtrip", msg);
    }

    /* 2. stbl_death_ejecta closure (Winds ON vs Winds OFF) across off-grid (M, Z) points */
    {
        double worst_closure = 0.0, worst_pisn_rem = 0.0, worst_fsn_ej = 0.0;
        int n_pts = 0, n_pisn = 0, n_fsn = 0;
        for (int iz = 0; iz < STBL_NZ - 1; iz++) {
            const double lz = 0.5 * (S.log_Z[iz] + S.log_Z[iz + 1]);
            for (int im = 0; im < STBL_NM - 1; im++) {
                const double lm = 0.5 * (S.log_M[im] + S.log_M[im + 1]);
                const double M_init = std::pow(10.0, lm);
#ifdef TEST_MODE_M1_NOWINDS
                const double M_death = M_init;
#else
                const double M_death = std::max(stbl_interp2d_rt_aware(T, S.M_preSN.data(), lm, lz, -1), 0.0);
#endif
                double mk[STBL_NELEM] = {0};
                const double mrem = stbl_death_ejecta(T, lm, lz, M_death, mk);
                double mej = 0.0;
                bool nonneg = (mrem >= -1e-14);
                for (int k = 0; k < STBL_NELEM; k++) {
                    if (mk[k] < 0.0) nonneg = false;
                    mej += mk[k];
                }
                if (M_death > 0.0) {
                    worst_closure = std::max(worst_closure, std::fabs((mrem + mej) - M_death) / M_death);
                }
                const int rt = stbl_remnant_type(T, lm, lz);
                if (rt == REM_PISN) {
                    worst_pisn_rem = std::max(worst_pisn_rem, std::fabs(mrem));
                    n_pisn++;
                }
#ifndef TEST_MODE_M1_NOWINDS
                if (rt == REM_FSN || rt == REM_DBH) {
                    worst_fsn_ej = std::max(worst_fsn_ej, mej);
                    n_fsn++;
                }
#endif
                if (!nonneg) worst_closure = 1.0;
                n_pts++;
            }
        }
        std::snprintf(msg, sizeof(msg), "%d off-grid deaths (%s), max |(rem+ej)-Md|/Md=%.2e, PISN rem=%.1e (n=%d), FSN/DBH ej=%.1e (n=%d)",
                      n_pts,
#ifdef TEST_MODE_M1_NOWINDS
                      "winds OFF",
#else
                      "winds ON",
#endif
                      worst_closure, worst_pisn_rem, n_pisn, worst_fsn_ej, n_fsn);
        check(worst_closure < 1e-12 && worst_pisn_rem == 0.0 && worst_fsn_ej == 0.0, "death_ejecta_closure", msg);
    }

    /* 3. 27-element slot round-trip (11 FIRE slots + 16 passive extra slots) */
    {
        MyFloat slots[NUM_METAL_SPECIES] = {0};
        double x_out[STELLAR_SOLAR_NELEM] = {0};
        stellar_element_abundance_to_slots(stellar_solar_massfrac, slots);
        stellar_element_abundance_from_slots(slots, x_out);
        double worst = 0.0;
        for (int k = 0; k < STELLAR_SOLAR_NELEM; k++) {
            worst = std::max(worst, std::fabs(x_out[k] - stellar_solar_massfrac[k]));
        }
        const double z_err = std::fabs(slots[0] - STELLAR_SOLAR_Z);
        std::snprintf(msg, sizeof(msg), "solar 27-elem -> 27 slots -> 27-elem max diff=%.2e, |Z[0]-0.014|=%.2e", worst, z_err);
        check(worst < 1e-12 && z_err < 1e-12, "element_slot_bijection_27", msg);
    }

    /* 4. Type Ia f_dead monotonicity & bounds */
    {
        bool ok_ia = true;
        for (int iz = 0; iz < STBL_NZ; iz++) {
            double prev = 0.0;
            for (int it = 0; it < 30; it++) {
                const double t_yr = std::pow(10.0, 6.4 + it * 0.14);
                const double fd = stbl_ia_fdead(T, t_yr, S.log_Z[iz]);
                if (fd < -1e-15 || fd > 1.0 + 1e-15 || fd + 1e-14 < prev) ok_ia = false;
                prev = fd;
            }
        }
        std::snprintf(msg, sizeof(msg), "stbl_ia_fdead monotone non-decreasing & in [0,1] across 15 Z x 30 ages");
        check(ok_ia, "type_ia_fdead_monotone", msg);
    }

    /* 5. Radiation band luminosities, PMS/death cutoffs, ionizing onset, and TreeCol vs M1 G0 parity */
    {
        const double M_test[4] = {1.0, 5.0, 25.0, 80.0};
        const double Z_test[4] = {0.014, 0.014, 0.014, 0.001};
        const float rho_test[4] = {1e-2, 1e-2, 1e-2, 1e-2};
        SingleStarRecordView R{M_test, Z_test, rho_test};
        particle_data pp[4];
        for (int i = 0; i < 4; i++) {
            pp[i].StarIdx = i + 1;
            pp[i].StellarAge = 0.0;
        }

        /* 5a. Ionizing onset: <0 for M<8, >= t_PMS for M>=8 */
        const double ton_5 = single_star_ionizing_onset_yr_core(T, R, pp, 1);
        const double ton_25 = single_star_ionizing_onset_yr_core(T, R, pp, 2);
        const double tpms_25 = stbl_interp2d(T, T.t_PMS, std::log10(25.0), std::log10(0.014));
        std::snprintf(msg, sizeof(msg), "t_on(5 Msun)=%.1f, t_on(25 Msun)=%.3e yr >= t_PMS=%.3e yr", ton_5, ton_25, tpms_25);
        check(ton_5 < 0.0 && ton_25 >= tpms_25, "ionizing_onset_yr", msg);

        /* 5b. PMS (age < t_PMS) and post-death (age > t_PMS + lt) emit 0 */
        double L[SINGLE_STAR_NBANDS], Lbol = 0.0;
        All.Time = 0.5 * tpms_25 * 1e-9;
        const int shine_pms = single_star_band_luminosities_core(T, R, pp, 2, L, &Lbol);
        const double lt_25 = stbl_interp2d(T, T.lifetime_yr, std::log10(25.0), std::log10(0.014));
        All.Time = (tpms_25 + 1.05 * lt_25) * 1e-9;
        const int shine_dead = single_star_band_luminosities_core(T, R, pp, 2, L, &Lbol);
        std::snprintf(msg, sizeof(msg), "shine(PMS)=%d, shine(dead)=%d", shine_pms, shine_dead);
        check(shine_pms == 0 && shine_dead == 0 && Lbol == 0.0, "pms_and_death_zero_radiation", msg);

        /* 5c. Active mid-MS radiation & mode-specific RT bin mapping */
        double worst_rel = 0.0;
        bool nonneg = true;
        for (int i = 1; i < 4; i++) {
            const double lm = std::log10(M_test[i]), lz = std::log10(Z_test[i]);
            const double tp = stbl_interp2d(T, T.t_PMS, lm, lz);
            const double lt = stbl_interp2d(T, T.lifetime_yr, lm, lz);
            All.Time = (tp + 0.3 * lt) * 1e-9;
            double Lb[SINGLE_STAR_NBANDS] = {0}, Lb_bol = 0.0;
            const int ok_b = single_star_band_luminosities_core(T, R, pp, i, Lb, &Lb_bol);
            double lum[N_RT_FREQ_BINS] = {0};
            const int ok_rt = single_star_rt_band_luminosities_core(T, R, i, 0, lum, pp);
            if (!ok_b || !ok_rt || !(Lb_bol > 0.0)) nonneg = false;
            if (Lb[SINGLE_STAR_BAND_NUV] < 0.0 || Lb[SINGLE_STAR_BAND_PE] < 0.0) nonneg = false;

#ifdef TEST_MODE_M1_NOWINDS
            /* M1 RT mode: (lum[NUV_6_8] + lum[PE_8_13.6]) * (c / c_tilde) * UNIT_LUM == FUV_total (6-13.6 eV) */
            const double rsol_inv = C_LIGHT_CODE / C_LIGHT_CODE_REDUCED;
            const double fuv_m1_tot = (lum[RT_FREQ_BIN_NUV] + lum[RT_FREQ_BIN_PHOTOELECTRIC]) * rsol_inv * UNIT_LUM_IN_CGS;
            const double fuv_true = Lb[SINGLE_STAR_BAND_PE] + std::max(0.0, Lb[SINGLE_STAR_BAND_68]);
            worst_rel = std::max(worst_rel, std::fabs(fuv_m1_tot - fuv_true) / std::max(fuv_true, 1e-30));
            if (M_test[i] >= 20.0 && !(lum[RT_FREQ_BIN_H0] > 0.0 && lum[RT_FREQ_BIN_He0] > 0.0)) nonneg = false;
#else
            /* TreeCol mode: check 4-band ionizing energy & photon rate conservation */
            const double fuv_tree = (lum[RT_FREQ_BIN_PHOTOELECTRIC] + lum[RT_FREQ_BIN_GENERIC_USER_FREQ]) * UNIT_LUM_IN_CGS;
            const double fuv_true = Lb[SINGLE_STAR_BAND_PE] + Lb[SINGLE_STAR_BAND_68];
            worst_rel = std::max(worst_rel, std::fabs(fuv_tree - fuv_true) / std::max(fuv_true, 1e-30));
            if (M_test[i] >= 20.0) {
                double Li[4] = {0}, Qi[4] = {0};
                single_star_ionizing_rates_core(T, R, pp, i, Li, Qi);
                const double Lsum = Li[0] + Li[1] + Li[2] + Li[3];
                const double Qsum = Qi[0] + Qi[1] + Qi[2] + Qi[3];
                const double la = std::log10(0.3 * lt);
                const double Ltot = single_star_band_lum_cgs(stbl_interp3d(T, T.log_L_ion_tot, lm, lz, la));
                const double Qtot = single_star_band_lum_cgs(stbl_interp3d(T, T.log_Q_ion, lm, lz, la));
                worst_rel = std::max(worst_rel, std::fabs(Lsum - Ltot) / Ltot);
                worst_rel = std::max(worst_rel, std::fabs(Qsum - Qtot) / Qtot);
                for (int b = 0; b < 4; b++) {
                    if (Li[b] < 0.0 || Qi[b] < 0.0) nonneg = false;
                }
            }
#endif
        }
        /* H- photodetachment band coupling sanity */
        double a_hm[3] = {0};
        sgchem_hminus_band_means(a_hm);
        const double khm = sgchem_hminus_rate_from_bands(a_hm, 1e-13, 2e-14, 5.257e-14);
        std::snprintf(msg, sizeof(msg), "%s band conservation max rel err=%.2e, k_H-(G0=1)=%.2e s^-1",
#ifdef TEST_MODE_M1_NOWINDS
                      "M1 4-bin + RSOL",
#else
                      "TreeCol + 4-bin He ion",
#endif
                      worst_rel, khm);
        check(nonneg && worst_rel < 1e-12 && khm > 0.0, "radiation_and_sgchem_bands", msg);
    }

#ifndef TEST_MODE_M1_NOWINDS
    /* 6. Check whether GIZMO header has the 9a6847e phase-matched wind_total upgrade */
    if constexpr (has_wind_total_member<StellarTablesView>::value) {
        double worst_pm = 0.0, min_vw = 1e9, worst_surf = 0.0;
        int n_off = 0;
        std::vector<double> wt_sum((size_t)STBL_NZ * STBL_NM, 0.0);
        for (int idx = 0; idx < STBL_NZ * STBL_NM; idx++) {
            for (int k = 0; k < STBL_NELEM; k++) wt_sum[idx] += S.elem_ej_wind_total[idx * STBL_NELEM + k];
        }
        for (int iz = 0; iz < STBL_NZ - 1; iz++) {
            const double lz = 0.5 * (S.log_Z[iz] + S.log_Z[iz + 1]);
            for (int im = 0; im < STBL_NM - 1; im++) {
                if (S.M_init[im] < 8.0) continue;
                const double lm = 0.5 * (S.log_M[im] + S.log_M[im + 1]);
                const double lt = stbl_interp2d(T, T.lifetime_yr, lm, lz);
                const double la_end = std::log10(lt);
                double got_w = 0.0;
                for (int k = 0; k < STBL_NELEM; k++) got_w += stbl_wind_cumulative(T, lm, lz, la_end, k);
                const double want_w = stbl_interp2d(T, wt_sum.data(), lm, lz);
                worst_pm = std::max(worst_pm, std::fabs(got_w - want_w) / std::pow(10.0, lm));

                const double la_99 = std::log10(std::max(0.99 * lt, 100.0));
                const double la_120 = std::log10(1.20 * lt);
                const double vw_end = stbl_v_wind(T, lm, lz, la_end);
                const double vw_past = stbl_v_wind(T, lm, lz, la_120);
                min_vw = std::min(min_vw, std::min(stbl_v_wind(T, lm, lz, la_99), vw_past));
                worst_pm = std::max(worst_pm, std::fabs(vw_past - vw_end) / std::max(vw_end, 1.0));
                double s_sum = 0.0, s_past = 0.0;
                for (int k = 0; k < STBL_NELEM; k++) {
                    s_sum += stbl_surface_abundance(T, lm, lz, la_99, k);
                    s_past += stbl_surface_abundance(T, lm, lz, la_120, k);
                }
                worst_surf = std::max(worst_surf, std::max(std::fabs(s_sum - 1.0), std::fabs(s_past - 1.0)));
                n_off++;
            }
            /* Exact grid-node check on stbl_v_wind at ZAMS */
            const double vw_grid = stbl_v_wind(T, S.log_M[90], S.log_Z[iz], S.log_age[0]);
            worst_pm = std::max(worst_pm, std::fabs(vw_grid - S.v_wind[STBL_IDX3(iz, 90, 0)]) / std::max((double)S.v_wind[STBL_IDX3(iz, 90, 0)], 1.0));
        }
        /* Also check 2D Z-dependent Type Ia interpolation */
        const double ia_lo = stbl_type_ia_yield(T, S.log_Z[0], ELEM_Ni);
        const double ia_hi = stbl_type_ia_yield(T, S.log_Z[STBL_NZ - 1], ELEM_Ni);
        std::snprintf(msg, sizeof(msg), "%d off-grid stars: max|wind(t_life)-total|/M=%.2e, min v_wind(0.99 lt)=%.1f km/s, max|Σsurf-1|=%.2e, Ia Ni(Zmin..Zmax)=%.4f..%.4f",
                      n_off, worst_pm, min_vw, worst_surf, ia_lo, ia_hi);
        check(worst_pm < 1e-12 && min_vw >= 10.0 - 1e-5 && worst_surf < 1e-5 && ia_hi > ia_lo,
              "phase_matched_9a6847e_reader_offgrid", msg);
    } else {
        std::printf("  [INFO] GIZMO stellar_evolution_tables.h is pre-9a6847e (no elem_ej_wind_total in StellarTablesView yet)\n");
    }
#endif

    return g_fails ? 1 : 0;
}
