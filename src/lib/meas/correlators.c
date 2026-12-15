/***********************************************************************
 *
 * Copyright (C) 2008 Carsten Urbach
 *
 * This file is part of tmLQCD.
 *
 * tmLQCD is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * tmLQCD is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with tmLQCD.  If not, see <http://www.gnu.org/licenses/>.
 ***********************************************************************/

#ifdef HAVE_CONFIG_H
#include <tmlqcd_config.h>
#endif
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#ifdef TM_USE_OMP
#include <omp.h>
#endif
#include "boundary.h"
#include "correlators.h"
#include "fatal_error.h"
#include "gamma.h"
#include "geometry_eo.h"
#include "gettime.h"
#include "global.h"
#include "invert_eo.h"
#include "io/params.h"
#include "io/spinor.h"
#include "io/utils.h"
#include "linalg/convert_eo_to_lexic.h"
#include "little_D.h"
#include "measurements.h"
#include "operator.h"
#include "operator/tm_operators_nd.h"
#include "ranlxs.h"
#include "solver/solver.h"
#include "source_generation.h"
#include "start.h"
#include "su3spinor.h"

#define TM_OMEAS_FILENAME_LENGTH 100

// The correlators are averaged over the sources (samples or source time slices) of a measurement:
// the correlators of each source, relative to its source time slice t0, are added to a sum over
// the sources, which is divided by the number of sources when it is written.

// adds the correlators c[t * n + k] (k = 0..n-1) of the global time slices t = 0..T_glob-1 of one
// source, relative to its source time slice t0, to the sum over the sources c_sum:
// c_sum[t * n + k] += c[((t0 + t) % T_glob) * n + k]. For the first source (first = true), c_sum
// is set instead, so that the average over one source is exactly the correlator of this source.
static void add_to_sum_over_sources(double *const c_sum, const double *const c, const size_t n,
                                    const int t0, const int T_glob, const bool first) {
  for (int t = 0; t < T_glob; t++) {
    for (size_t k = 0; k < n; k++) {
      const double c_t = c[(size_t)((t0 + t) % T_glob) * n + k];
      c_sum[(size_t)t * n + k] = first ? c_t : c_sum[(size_t)t * n + k] + c_t;
    }
  }
}

// writes the average over n_sources sources of a correlator, c_sum[t * stride] / n_sources
// (c_sum: sum over the sources, t = 0..T_glob-1 relative to the source time slice t0), as the
// lines "<prefix>  t  C(t0+t)" for t = 0..T_glob-1 (heavy_mesons, os_mesons)
static void write_correlator(FILE *const ofs, const char *const prefix, const double *const c_sum,
                             const size_t stride, const int n_sources, const int T_glob) {
  for (int t = 0; t < T_glob; t++) {
    fprintf(ofs, "%s  %d  %.16e\n", prefix, t, c_sum[(size_t)t * stride] / n_sources);
  }
}

// writes the same average in the folded onlinemeas format: one line "<prefix>  t  C(t)  C(-t)"
// for t = 0..T_glob/2 with C(-t) = C(T_glob-t), C(-0) and C(-T_glob/2) are set to zero
static void write_correlator_folded(FILE *const ofs, const char *const prefix,
                                    const double *const c_sum, const size_t stride,
                                    const int n_sources, const int T_glob) {
  int t;
  fprintf(ofs, "%s  0  %.16e  %.16e\n", prefix, c_sum[0] / n_sources, 0.0);
  for (t = 1; t < T_glob / 2; t++) {
    fprintf(ofs, "%s  %d  %.16e  %.16e\n", prefix, t, c_sum[(size_t)t * stride] / n_sources,
            c_sum[(size_t)(T_glob - t) * stride] / n_sources);
  }
  fprintf(ofs, "%s  %d  %.16e  %.16e\n", prefix, t, c_sum[(size_t)t * stride] / n_sources, 0.0);
}

// The heavy- and OS-meson correlators are written into self-describing files (see
// doc/output.tex): a header of '#' lines (measurement, sources, lattice, normalisation,
// operators, definitions of the labels) and the lines
// "label  q1  q2  sink  source  t  C(t0+t)" (t = 0..T-1), where q1, q2 are the operator indices of
// the two quarks (heavier first) and sink, source the interpolators.
// Normalisation of all correlator files (onlinemeas, heavy_mesons, os_mesons):
// C_phys / (2 kappa_q1 kappa_q2), where C_phys is computed with the propagators of the physical
// operators and kappa_q is the kappa of the operator of quark q (all equal in a unitary setup).
// op_invert returns the physical propagator (it multiplies the inverse of the hopping-parameter
// normalised matrix by 2 kappa), the doublet inverter the physical propagator / (2 kappa).

// writes the header of a self-describing correlator file: title, number of sources, lattice,
// normalisation, the table of the operators ops[0..n_ops-1] with their roles, the lines of
// definitions (NULL-terminated) and the column names
static void write_correlator_header(FILE *const ofs, const char *const title, const int id,
                                    const int traj, const int n_sources,
                                    const char *const normalisation, const int n_ops,
                                    const int *const ops, const char *const *const roles,
                                    const char *const *const definitions) {
  fprintf(ofs, "# %s, CORRELATORS measurement %d, trajectory %d\n", title, id, traj);
  fprintf(ofs, "# average over %d source(s), T = %d, LX = %d, LY = %d, LZ = %d\n", n_sources,
          g_nproc_t * T, g_nproc_x * LX, g_nproc_y * LY, g_nproc_z * LZ);
  fprintf(ofs, "# normalisation: %s\n", normalisation);
  fprintf(ofs, "# operators: index  quark  kappa  2KappaMu (2KappaMuBar)  2KappaEpsBar  c_sw\n");
  for (int k = 0; k < n_ops; k++) {
    const operator*const optr = &operator_list[ops[k]];
    const bool doublet = (optr->type == DBTMWILSON || optr->type == DBCLOVER);
    const bool clover = (optr->type == CLOVER || optr->type == DBCLOVER);
    fprintf(ofs, "#   %2d  %-7s  %.16e  %.16e  %.16e  %.16e\n", ops[k], roles[k], optr->kappa,
            doublet ? optr->mubar : optr->mu, doublet ? optr->epsbar : 0.0,
            clover ? optr->c_sw : 0.0);
  }
  for (const char *const *d = definitions; *d != NULL; d++) {
    fprintf(ofs, "# %s\n", *d);
  }
  fprintf(ofs, "# columns: label  q1  q2  sink  source  t  C(t0+t), t = 0 ... T-1\n");
}

// writes one correlator (see write_correlator) of a self-describing correlator file, with the
// line prefix "label  q1  q2  sink  source"
static void write_labelled_correlator(FILE *const ofs, const char *const label, const int q1,
                                      const int q2, const char *const sink,
                                      const char *const source, const double *const c_sum,
                                      const size_t stride, const int n_sources,
                                      const int T_glob) {
  char prefix[64];
  snprintf(prefix, sizeof(prefix), "%-6s  %2d  %2d  %-4s  %-4s", label, q1, q2, sink, source);
  write_correlator(ofs, prefix, c_sum, stride, n_sources, T_glob);
}

// OS-meson correlators per time slice, l = 0..3: K, K0, eta_s (connected), ssbarp for a strange
// quark, D, D0, eta_c (connected), ccbarp for a charm quark, and l = 0..1: Ds, Ds0 for a pair of a
// charm and a strange quark, see os_mesons_measurement
#define OS_N_CORR 4
#define OS_N_DS 2

// OS quark flavours. The OS quarks k = 0, 1, ... of a correlator measurement are the operators of
// OSMesonsStrangeOperators followed by those of OSMesonsCharmOperators (input order). Strange and
// charm quarks are computed in the same way, they differ only in these names.
enum { OS_STRANGE, OS_CHARM };
static const struct {
  const char *name;               // quark (role in the header of os_mesons.<traj>)
  const char *keyword;            // input keyword of the operator list
  const char *label[OS_N_CORR];   // labels of the correlators l in os_mesons.<traj>
  const char *definition;         // their definition (header line)
} os_flavour[2] = {
    {"strange",
     "OSMesonsStrangeOperators",
     {"K", "K0", "eta_s", "ssbarp"},
     "K = dbar i g5 s, K0 = dbar i g5 s', eta_s = s''bar i g5 s (connected), ssbarp = s'bar i g5 "
     "s (physical basis, see doc/os_mesons.tex)"},
    {"charm",
     "OSMesonsCharmOperators",
     {"D", "D0", "eta_c", "ccbarp"},
     "D = dbar i g5 c, D0 = dbar i g5 c', eta_c = c''bar i g5 c (connected), ccbarp = c'bar i g5 "
     "c (physical basis, see doc/os_mesons.tex)"}};

// number of OS quarks of the measurement meas, and flavour and operator index of the OS quark k
static inline int os_no_quarks(const measurement *const meas) {
  return meas->no_os_strange_operators + meas->no_os_charm_operators;
}
static inline int os_quark_flavour(const measurement *const meas, const int k) {
  return (k < meas->no_os_strange_operators) ? OS_STRANGE : OS_CHARM;
}
static inline int os_quark_operator(const measurement *const meas, const int k) {
  return (k < meas->no_os_strange_operators)
             ? meas->os_strange_operators[k]
             : meas->os_charm_operators[k - meas->no_os_strange_operators];
}

// sums over the sources of the OS-meson correlators (c_sum_os, see os_mesons_measurement): the
// OS_N_CORR correlators of the OS quark k at c_sum_os + k * T_glob * OS_N_CORR, followed by the
// OS_N_DS correlators of the pairs of the charm quark k_c and the strange quark k_s (charm
// operators in the outer loop, both in input order) at c_sum_os + os_ds_offset(meas, k_c, k_s)
static inline size_t os_ds_offset(const measurement *const meas, const int k_c, const int k_s,
                                  const int T_glob) {
  return ((size_t)os_no_quarks(meas) * OS_N_CORR +
          ((size_t)k_c * meas->no_os_strange_operators + k_s) * OS_N_DS) *
         T_glob;
}
static inline size_t os_sum_size(const measurement *const meas, const int T_glob) {
  return os_ds_offset(meas, meas->no_os_charm_operators, 0, T_glob);
}

// whether the correlator measurement id uses operator i: 0 is the light quark, 1 the heavy
// doublet (HeavyMesons = yes), the operators in OSMesonsStrangeOperators and
// OSMesonsCharmOperators the OS quarks (OSMesons = yes)
static bool correlators_uses_operator(const int id, const int i) {
  const measurement *const meas = &measurement_list[id];
  if (i == 0 || (i == 1 && meas->measure_heavy_mesons)) {
    return true;
  }
  for (int k = 0; meas->measure_os_mesons && k < os_no_quarks(meas); k++) {
    if (os_quark_operator(meas, k) == i) {
      return true;
    }
  }
  return false;
}

// checks the input of the Osterwalder-Seiler (OS) strange and charm quarks of the correlator
// measurement id (OSMesons = yes), the type of the light quark operator 0 is checked before:
// fatal error if neither OSMesonsStrangeOperators nor OSMesonsCharmOperators is given, if the
// light quark has 2KappaMu = 0, or if an entry is 0, not defined, not of type TMWILSON or CLOVER,
// has 2KappaMu = 0 (the default if 2KappaMu is missing) or 2KappaMu of the opposite sign of the
// light quark, or is listed more than once (also in both lists).
// At maximal twist, the correlators K+-, K0 (D+-, D0) are pseudoscalar correlators only if s (c)
// is twisted like the light quark (u) and s' (c') like d; otherwise (opposite sign, or an
// untwisted light quark) they are not (opposite sign: scalar correlators). With print_warnings,
// warnings if kappa or c_sw differ from the light quark.
static void os_mesons_check_input(const int id, const bool print_warnings) {
  const measurement *const meas = &measurement_list[id];
  char error[500];
  if (os_no_quarks(meas) == 0) {
    snprintf(error, sizeof(error),
             "OSMesons = yes, but neither OSMesonsStrangeOperators nor OSMesonsCharmOperators "
             "given in measurement %d",
             id);
    fatal_error(error, __func__);
  }
  const operator*const optr_l = &operator_list[0];
  if (optr_l->mu == 0.0) {
    snprintf(error, sizeof(error),
             "OSMesons = yes needs a twisted light quark: the light quark operator 0 has "
             "2KappaMu = 0 (measurement %d)",
             id);
    fatal_error(error, __func__);
  }
  // c_sw of the clover term (none for TMWILSON and WILSON)
  const double csw_l = (optr_l->type == CLOVER) ? optr_l->c_sw : 0.0;
  for (int k = 0; k < os_no_quarks(meas); k++) {
    const int i = os_quark_operator(meas, k);
    const int f = os_quark_flavour(meas, k);
    const char *problem = NULL;
    if (i == 0) {
      problem = "is the light quark operator";
    } else if (i >= no_operators) {
      problem = "is not defined in the input file";
    } else if (operator_list[i].type != TMWILSON && operator_list[i].type != CLOVER) {
      problem = "is not of type TMWILSON or CLOVER";
    } else if (operator_list[i].mu == 0.0) {
      problem = "has 2KappaMu = 0 (2KappaMu missing?)";
    } else if (operator_list[i].mu * optr_l->mu < 0.0) {
      problem = (f == OS_STRANGE)
                    ? "has 2KappaMu of the opposite sign of the light quark operator 0 (the sign "
                      "of s must be the one of the light quark, s' gets the opposite sign)"
                    : "has 2KappaMu of the opposite sign of the light quark operator 0 (the sign "
                      "of c must be the one of the light quark, c' gets the opposite sign)";
    } else {
      for (int l = 0; l < k; l++) {
        if (os_quark_operator(meas, l) == i) {
          problem = (os_quark_flavour(meas, l) == f) ? "is listed more than once"
                                                     : "is also listed in OSMesonsStrangeOperators";
        }
      }
    }
    if (problem != NULL) {
      snprintf(error, sizeof(error), "OS %s quark operator %d (%s of measurement %d) %s",
               os_flavour[f].name, i, os_flavour[f].keyword, id, problem);
      fatal_error(error, __func__);
    }

    const operator*const optr_q = &operator_list[i];
    const double csw_q = (optr_q->type == CLOVER) ? optr_q->c_sw : 0.0;
    if (print_warnings && g_proc_id == 0 &&
        (optr_q->kappa != optr_l->kappa || csw_q != csw_l)) {
      fprintf(stderr,
              "Warning! OS %s quark operator %d: kappa = %.16e, c_sw = %.16e differ from "
              "the light quark operator 0: kappa = %.16e, c_sw = %.16e (c_sw = 0: no clover "
              "term)!\n",
              os_flavour[f].name, i, optr_q->kappa, csw_q, optr_l->kappa, csw_l);
    }
  }
}

// maximal NoSamples: the sources of one configuration (nstore) get the seeds
// seed + sample + 970 t + 5300 nstore, with t = t0 for the light (and OS) and t = t0 + T_glob for
// the heavy sources (source_generation_pion_only, eo_source_spinor_field_spin_diluted_oet_ts).
// Two of them are equal only if their samples differ by a non-zero multiple of 970, so with at
// most 970 samples every source of a configuration has a different noise.
#define CORRELATORS_MAX_SAMPLES 970

// checks the input of the correlator measurement id: fatal error if NoSamples is not in
// 1..CORRELATORS_MAX_SAMPLES (unless AllTimeSlices = yes, which overrides NoSamples), if the light
// quark operator 0 is not defined or not of type TMWILSON, WILSON or CLOVER, if HeavyMesons = yes
// and the heavy doublet operator 1 is not defined or not of type DBTMWILSON or DBCLOVER, or for
// invalid OS quark input (OSMesons = yes, see os_mesons_check_input). With
// print_warnings, also the warnings of os_mesons_check_input, a warning for operators that are
// not used and, with HeavyMesons = yes, a warning for twisted boundary conditions (see below).
void correlators_check_input(const int id, const bool print_warnings) {
  const measurement *const meas = &measurement_list[id];
  char error[500];
  if (!meas->all_time_slices &&
      (meas->no_samples < 1 || meas->no_samples > CORRELATORS_MAX_SAMPLES)) {
    snprintf(error, sizeof(error),
             "NoSamples = %d of the correlator measurement %d is not in 1..%d (with more than %d "
             "samples, sources of the same configuration would get the same noise)",
             meas->no_samples, id, CORRELATORS_MAX_SAMPLES, CORRELATORS_MAX_SAMPLES);
    fatal_error(error, __func__);
  }
  if (no_operators < 1 || (operator_list[0].type != TMWILSON && operator_list[0].type != WILSON &&
                           operator_list[0].type != CLOVER)) {
    snprintf(error, sizeof(error),
             "the correlator measurement %d needs the light quark operator 0 of type TMWILSON, "
             "WILSON or CLOVER%s",
             id, no_operators < 1 ? ", but no operator is defined in the input file" : "");
    fatal_error(error, __func__);
  }
  if (meas->measure_heavy_mesons && (no_operators < 2 || (operator_list[1].type != DBTMWILSON &&
                                                          operator_list[1].type != DBCLOVER))) {
    snprintf(error, sizeof(error),
             "HeavyMesons = yes needs the heavy doublet operator 1 of type DBTMWILSON or "
             "DBCLOVER%s (measurement %d)",
             no_operators < 2 ? ", but it is not defined in the input file" : "", id);
    fatal_error(error, __func__);
  }
  if (meas->measure_os_mesons) {
    os_mesons_check_input(id, print_warnings);
  }
  // heavy_mesons.N leaves out the heavy-heavy correlators that vanish by parity and charge
  // conjugation (doc/heavy_mesons.tex). This holds for periodic or antiperiodic quark boundary
  // conditions (integer ThetaT, ThetaX, ThetaY, ThetaZ). Twisted boundary conditions break both
  // symmetries, so the left-out correlators no longer vanish: warn.
  if (print_warnings && g_proc_id == 0 && meas->measure_heavy_mesons &&
      (X0 != rint(X0) || X1 != rint(X1) || X2 != rint(X2) || X3 != rint(X3))) {
    fprintf(stderr,
            "Warning! Twisted boundary conditions (ThetaT, ThetaX, ThetaY, ThetaZ = %g, %g, %g, "
            "%g) break parity and charge conjugation: the heavy-heavy correlators left out of "
            "heavy_mesons.N no longer vanish (doc/heavy_mesons.tex)!\n",
            X0, X1, X2, X3);
  }
  if (print_warnings && g_proc_id == 0) {
    bool first = true;
    for (int i = 1; i < no_operators; i++) {
      if (!correlators_uses_operator(id, i)) {
        fprintf(stderr, first ? "Warning! operator(s) %d" : ", %d", i);
        first = false;
      }
    }
    if (!first) {
      fprintf(stderr,
              " not used by the correlator online measurement (it uses operator 0 for the light "
              "quark, 1 for the heavy doublet with HeavyMesons = yes and OSMesonsStrangeOperators, "
              "OSMesonsCharmOperators with OSMesons = yes)!\n");
    }
  }
}

static void os_mesons_measurement(const int id, const char *const suffix, const int t0,
                                  spinor *const xi[2], spinor *const psi_u[2],
                                  double *const c_sum_os, const bool first);
static void os_mesons_write(const int id, const int traj, const double *const c_sum_os,
                            const int n_sources);

/******************************************************
 *
 * This routine computes the correlators (onlinemeas types 1, 2, 6)
 * Re <P P^+>, Re -i<A0 P^+> and Re <V0 P^+> (sink operator first,
 * P = dbar i g5 u, A0 = dbar g0 g5 u, V0 = dbar g0 u, g0 of doc/gamma.tex;
 * the _gamma0 macro below is -g0)
 * using a stochastic time slice source
 * and only one inversion (actually A_0)
 *
 * for <P A0^+> we would need another inversion
 *
 *
 *
 ******************************************************/
void light_correlators_measurement(const int traj, const int id, const int ieo) {
  tm_stopwatch_push(&g_timers, __func__, "");
  // int i, j, t, tt, t0;
  double *Cpp = NULL, *Cpa = NULL, *Cp4 = NULL;
  double res = 0., respa = 0., resp4 = 0.;

  float tmp;
  operator* optr;
#ifdef TM_USE_MPI
  double mpi_res = 0., mpi_respa = 0., mpi_resp4 = 0.;
  // send buffer for MPI_Gather
  double *sCpp = NULL, *sCpa = NULL, *sCp4 = NULL;
#endif
  FILE *ofs;
  char filename[TM_OMEAS_FILENAME_LENGTH];
  spinor phi;

  init_operators();
  // light quark operator 0 (type checked by correlators_check_input)
  optr = &operator_list[0];
  // we don't want to do inversion twice for this purpose here
  optr->DownProp = 0;

  if (ranlxs_init == 0) {
    rlxs_init(1, 123456);
  }

  // there are three modes of operation
  // 1) one single time-slice source (default)
  // 2) no_samples time-slice sources on random time-slices
  // 3) one sample on all time-slices
  int max_samples = measurement_list[id].all_time_slices ? 1 : measurement_list[id].no_samples;
  int max_time_slices =
      measurement_list[id].all_time_slices ? measurement_list[id].max_source_slice : 1;
  // the correlators are averaged over all n_sources sources
  const int n_sources = max_samples * max_time_slices;
  const int T_glob = g_nproc_t * T;
  // sums over the sources of the types 1, 2, 6 relative to the source time slice
  // (c_sum[k * T_glob + t]) and of the OS-meson correlators (c_sum_os, see os_mesons_measurement),
  // on the rank that writes the output
  double *const c_sum = calloc((size_t)3 * T_glob, sizeof(double));
  double *const c_sum_os =
      measurement_list[id].measure_os_mesons
          ? calloc(os_sum_size(&measurement_list[id], T_glob), sizeof(double))
          : NULL;
  for (int sample = 0; sample < max_samples; sample++) {
    for (int ts = 0; ts < max_time_slices; ts++) {
      const bool first_source = (sample == 0 && ts == 0);
      // suffix of the files of the sources and propagators of the OS mesons
      char suffix[32];
      if (max_samples == 1 && max_time_slices == 1) {
        snprintf(suffix, sizeof(suffix), "%06d", traj);
      } else if (max_samples == 1 && max_time_slices > 1) {
        snprintf(suffix, sizeof(suffix), "t%03d.%06d", ts, traj);
      } else {
        snprintf(suffix, sizeof(suffix), "s%03d.%06d", sample, traj);
      }
      /* generate random timeslice */
      int t0 = ts;
      if (!measurement_list[id].all_time_slices) {
        ranlxs(&tmp, 1);
        t0 = (int)(measurement_list[id].max_source_slice * tmp);
      }
#ifdef TM_USE_MPI
      MPI_Bcast(&t0, 1, MPI_INT, 0, MPI_COMM_WORLD);
#endif
      if (g_debug_level > 1 && g_proc_id == 0) {
        printf("# timeslice set to %d (T=%d) for online measurement\n", t0, g_nproc_t * T);
        printf("# online measurements parameters: kappa = %.12f, mu = %.12f\n", optr->kappa,
               optr->mu / 2. / optr->kappa);
      }
      // atime = gettime();

#ifdef TM_USE_MPI
      sCpp = (double *)calloc(T, sizeof(double));
      sCpa = (double *)calloc(T, sizeof(double));
      sCp4 = (double *)calloc(T, sizeof(double));
      if (g_mpi_time_rank == 0) {
        Cpp = (double *)calloc(g_nproc_t * T, sizeof(double));
        Cpa = (double *)calloc(g_nproc_t * T, sizeof(double));
        Cp4 = (double *)calloc(g_nproc_t * T, sizeof(double));
      }
#else
      Cpp = (double *)calloc(T, sizeof(double));
      Cpa = (double *)calloc(T, sizeof(double));
      Cp4 = (double *)calloc(T, sizeof(double));
#endif
      source_generation_pion_only(g_spinor_field[0], g_spinor_field[1], t0, sample, traj,
                                  measurement_list[id].seed);
      optr->sr0 = g_spinor_field[0];
      optr->sr1 = g_spinor_field[1];
      optr->prop0 = g_spinor_field[2];
      optr->prop1 = g_spinor_field[3];
      // the propagator fields are the initial guess of the inversion (e.g. CG): start from zero,
      // not from whatever the HMC or a previous measurement left in these work fields
      zero_spinor_field(g_spinor_field[2], VOLUME / 2);
      zero_spinor_field(g_spinor_field[3], VOLUME / 2);

      // op_id = 0, index_start = 0, write_prop = 0
      optr->inverter(0, 0, 0);

      /* now we bring it to normal format */
      /* here we use implicitly DUM_MATRIX and DUM_MATRIX+1 */
      convert_eo_to_lexic(g_spinor_field[DUM_MATRIX], g_spinor_field[2], g_spinor_field[3]);

      /* now we sum only over local space for every t */
      for (int t = 0; t < T; t++) {
        int j = g_ipt[t][0][0][0];
        res = 0.;
        respa = 0.;
        resp4 = 0.;
        for (int i = j; i < j + LX * LY * LZ; i++) {
          res += _spinor_prod_re(g_spinor_field[DUM_MATRIX][i], g_spinor_field[DUM_MATRIX][i]);
          _gamma0(phi, g_spinor_field[DUM_MATRIX][i]);
          respa += _spinor_prod_re(g_spinor_field[DUM_MATRIX][i], phi);
          _gamma5(phi, phi);
          resp4 += _spinor_prod_im(g_spinor_field[DUM_MATRIX][i], phi);
        }

#if defined TM_USE_MPI
        MPI_Reduce(&res, &mpi_res, 1, MPI_DOUBLE, MPI_SUM, 0, g_mpi_time_slices);
        res = mpi_res;
        MPI_Reduce(&respa, &mpi_respa, 1, MPI_DOUBLE, MPI_SUM, 0, g_mpi_time_slices);
        respa = mpi_respa;
        MPI_Reduce(&resp4, &mpi_resp4, 1, MPI_DOUBLE, MPI_SUM, 0, g_mpi_time_slices);
        resp4 = mpi_resp4;
        sCpp[t] = +res / (g_nproc_x * LX) / (g_nproc_y * LY) / (g_nproc_z * LZ) / 2. / optr->kappa /
                  optr->kappa;
        sCpa[t] = -respa / (g_nproc_x * LX) / (g_nproc_y * LY) / (g_nproc_z * LZ) / 2. /
                  optr->kappa / optr->kappa;
        sCp4[t] = +resp4 / (g_nproc_x * LX) / (g_nproc_y * LY) / (g_nproc_z * LZ) / 2. /
                  optr->kappa / optr->kappa;
#else
        Cpp[t] = +res / (g_nproc_x * LX) / (g_nproc_y * LY) / (g_nproc_z * LZ) / 2. / optr->kappa /
                 optr->kappa;
        Cpa[t] = -respa / (g_nproc_x * LX) / (g_nproc_y * LY) / (g_nproc_z * LZ) / 2. /
                 optr->kappa / optr->kappa;
        Cp4[t] = +resp4 / (g_nproc_x * LX) / (g_nproc_y * LY) / (g_nproc_z * LZ) / 2. /
                 optr->kappa / optr->kappa;
#endif
      }

#ifdef TM_USE_MPI
      /* some gymnastics needed in case of parallelisation */
      if (g_mpi_time_rank == 0) {
        MPI_Gather(sCpp, T, MPI_DOUBLE, Cpp, T, MPI_DOUBLE, 0, g_mpi_SV_slices);
        MPI_Gather(sCpa, T, MPI_DOUBLE, Cpa, T, MPI_DOUBLE, 0, g_mpi_SV_slices);
        MPI_Gather(sCp4, T, MPI_DOUBLE, Cp4, T, MPI_DOUBLE, 0, g_mpi_SV_slices);
      }
#endif

      /* and add everything to the sums over the sources */
      if (g_mpi_time_rank == 0 && g_proc_coords[0] == 0) {
        // types 1, 2, 6, relative to the source time slice t0
        const double *const C[3] = {Cpp, Cpa, Cp4};
        for (int k = 0; k < 3; k++) {
          add_to_sum_over_sources(c_sum + (size_t)k * T_glob, C[k], 1, t0, T_glob, first_source);
        }
      }
#ifdef TM_USE_MPI
      if (g_mpi_time_rank == 0) {
        free(Cpp);
        free(Cpa);
        free(Cp4);
      }
      free(sCpp);
      free(sCpa);
      free(sCp4);
      MPI_Barrier(MPI_COMM_WORLD);
#else
      free(Cpp);
      free(Cpa);
      free(Cp4);
#endif

      // OS mesons: same source and light propagator (the inversion above does not change the
      // source, the contraction above does not change the propagator)
      if (measurement_list[id].measure_os_mesons) {
        spinor *const xi[2] = {g_spinor_field[0], g_spinor_field[1]};
        spinor *const psi_u[2] = {g_spinor_field[2], g_spinor_field[3]};
        os_mesons_measurement(id, suffix, t0, xi, psi_u, c_sum_os, first_source);
      }
    }  // for(max_time_slices)
  }  // for(max_samples)

  /* write the averages over the sources into a file */
  if (g_mpi_time_rank == 0 && g_proc_coords[0] == 0) {
    // types 1, 2, 6
    const int type[3] = {1, 2, 6};
    snprintf(filename, TM_OMEAS_FILENAME_LENGTH, "onlinemeas.%06d", traj);
    ofs = fopen(filename, "w");
    for (int k = 0; k < 3; k++) {
      char prefix[32];
      snprintf(prefix, sizeof(prefix), "%d  1", type[k]);
      write_correlator_folded(ofs, prefix, c_sum + (size_t)k * T_glob, 1, n_sources, T_glob);
    }
    fclose(ofs);
  }
  if (measurement_list[id].measure_os_mesons) {
    os_mesons_write(id, traj, c_sum_os, n_sources);
  }
  free(c_sum);
  free(c_sum_os);
  // etime = gettime();
  // if(g_proc_id == 0 && g_debug_level > 0) {
  //   printf("ONLINE: measurement done int t/s = %1.4e\n", etime - atime);
  // }
  tm_stopwatch_pop(&g_timers, 0, 1, "");
  return;
}

// write one even-odd spinor field as a record of a LIME file (collective: all ranks must call it)
// append = 0 --> new file, 1 --> append the record to the existing file
// NOTE: the etmc-source/propagator-format records continue a LIME message (MB=0) and cannot be
// the first record of a writer, so only a self-contained propagator-type record is written
// when the file is created. Each field can be read back with read_spinor(even, odd, filename, n).
static void write_eo_spinor_field(char *filename, spinor *even, spinor *odd, const int append) {
  WRITER *writer = NULL;
  construct_writer(&writer, filename, append);
  if (!append) {
    write_propagator_type(writer, 0);
  }
  write_spinor(writer, &even, &odd, 1, 64);
  destruct_writer(writer);
}

// sums the per-thread partial sums corr_thr[thread][t][l] of n_corr correlators per local time
// slice t (heavy- and OS-meson contractions) over the threads (in thread order, deterministic for a
// given number of threads) and over the ranks of each time slice, and gathers all time slices into
// corr[t * n_corr + l] on the rank that writes the output; corr_loc and corr_red: work arrays of
// T * n_corr doubles (not used without MPI)
static void correlators_reduce(const double *const corr_thr, const int nthreads,
                             const size_t n_corr, double *const corr_loc,
                             double *const corr_red, double *const corr) {
#ifdef TM_USE_MPI
  double *const sum_thr = corr_loc;
#else
  double *const sum_thr = corr;  // without MPI the sum over the threads is the result
  (void)corr_loc;
  (void)corr_red;
#endif
  // sum over the threads (in thread order)
  for (size_t l = 0; l < (size_t)T * n_corr; l++) {
    double sum = 0.0;
    for (int thr = 0; thr < nthreads; thr++) {
      sum += corr_thr[(size_t)thr * T * n_corr + l];
    }
    sum_thr[l] = sum;
  }
#ifdef TM_USE_MPI
  // sum over the ranks of each local time slice and gather of all time slices on the rank
  // that writes the output
  const int count = (int)(T * n_corr);
  MPI_Reduce(corr_loc, corr_red, count, MPI_DOUBLE, MPI_SUM, 0, g_mpi_time_slices);
  if (g_mpi_time_rank == 0) {
    MPI_Gather(corr_red, count, MPI_DOUBLE, corr, count, MPI_DOUBLE, 0, g_mpi_SV_slices);
  }
#endif
}

// scalar product conj(a)^T b of two colour vectors
static inline double complex colour_prod(const su3_vector *const a, const su3_vector *const b) {
  return conj(a->c0) * b->c0 + conj(a->c1) * b->c1 + conj(a->c2) * b->c2;
}

// correlators of the heavy-meson measurement per time slice: 3 light (Cpp, Cpa, Cp4; pi with
// sink P, A0, V0) at 0..2 and 16 heavy-light (KD) at hm_heavy_index(hi, hj, g1, g2):
// 16 = (2*2)_{h_1 h_2} * (2*2)_{Gamma_1 Gamma_2}, hi: c,s, Gamma = 1, gamma_5
#define HM_LIGHT 3
#define HM_N_CORR (HM_LIGHT + 16)
static inline size_t hm_heavy_index(const size_t hi, const size_t hj, const size_t g1,
                                    const size_t g2) {
  return HM_LIGHT + ((hi * 2 + hj) * 2 + g1) * 2 + g2;
}

// heavy-heavy (hh): connected correlators C_AB of the bilinears O_A = chibar G_A chi of the heavy
// doublet, with G = Gamma T, Gamma = 1 (S) or i gamma_5 (P) and T = 1, tau_1, tau_2, tau_3.
// Operator index A = 2 * T + g (g = 0: S, g = 1: P); A is the sink, B the source.
// Parity and charge conjugation split the 8 operators into the 4 blocks of hm_hh_block, and the
// correlators between different blocks vanish (doc/heavy_mesons.tex). So only the 20 correlators
// within the blocks are computed and written: block by block, each block as its full matrix
// (sink outer, source inner).
// The contractions accumulate HM_HH_RAW sums per time slice (see heavy_mesons_contractions): the
// products <psi_a', psi_a> of the heavy propagators psi_a of one beta, a = 2 F + f (source flavor
// F, sink flavor f), for the 10 pairs a' <= a, separately for the upper (spin 0, 1) and the lower
// (spin 2, 3) components, summed over the sites and over beta with the weight 1 (w = 0) or
// gamma_5[beta][beta] (w = 1).
#define HM_HH_OPS 8
static const char *const hm_hh_operator[HM_HH_OPS] = {"S_1",  "P_1",  "S_t1", "P_t1",
                                                      "S_t2", "P_t2", "S_t3", "P_t3"};
// the blocks {S_1 P_t1 S_t3} {P_1 S_t1 P_t3} {S_t2} {P_t2} in the order of the output
#define HM_HH_BLOCKS 4
static const struct {
  size_t n;      // number of operators
  size_t op[3];  // operator indices A
} hm_hh_block[HM_HH_BLOCKS] = {{3, {0, 3, 6}}, {3, {1, 2, 7}}, {1, {4}}, {1, {5}}};
#define HM_HH (3 * 3 + 3 * 3 + 1 + 1)  // number of entries C_AB: sum of n * n over the blocks
#define HM_HH_PAIRS 10
#define HM_HH_RAW (2 * HM_HH_PAIRS * 2 * 2)  // weight w, pair p, upper/lower h, real/imaginary
static inline size_t hm_hh_raw_index(const size_t w, const size_t p, const size_t h) {
  return ((w * HM_HH_PAIRS + p) * 2 + h) * 2;
}
// index p of the pair a' <= a (a, a' = 0..3)
static inline size_t hm_hh_pair(const size_t a1, const size_t a) {
  return a1 * 4 - a1 * (a1 + 1) / 2 + a;
}

// the connected heavy-heavy correlators out[k] (k = 0..HM_HH-1 in the order of the output, see
// above) of one time slice from its sums raw. With the tau_3 gamma_5 hermiticity
// S_h(y|x) = tau_3 gamma_5 S_h(x|y)^+ gamma_5 tau_3 of the doublet (doc/heavy_mesons.tex) the
// one-end estimator is
//   C_AB = - 1/V_s sum_{beta, F, F'} (G_B tau_3 gamma_5)_{F beta, F' beta}
//          sum_x psi_{F' beta}^+ (gamma_5 tau_3 G_A) psi_{F beta}
// (G_B tau_3 gamma_5 is diagonal in spin: only products with the same beta). Within the blocks
// C_AB is real for every noise sample (doc/heavy_mesons.tex), the real part is taken. The heavy
// propagators are the physical ones / (2 kappa_h), so the factor 2 gives C_phys / (2 kappa_h^2).
static void heavy_mesons_hh(const double *const raw, double *const out, const double vol_fact) {
  // flavor matrices tau_3 T (sink) and T tau_3 (source) for T = 1, tau_1, tau_2, tau_3
  const double complex t3_T[4][2][2] = {{{1, 0}, {0, -1}},
                                        {{0, 1}, {-1, 0}},
                                        {{0, -I}, {-I, 0}},
                                        {{1, 0}, {0, 1}}};
  const double complex T_t3[4][2][2] = {{{1, 0}, {0, -1}},
                                        {{0, -1}, {1, 0}},
                                        {{0, I}, {I, 0}},
                                        {{1, 0}, {0, 1}}};
  // Y[w][s][a'][a] = sum <psi_a', s psi_a> with s = 0: 1 (upper + lower), s = 1: gamma_5
  // (upper - lower); a' > a from the hermiticity of 1 and gamma_5
  double complex Y[2][2][4][4];
  for (size_t w = 0; w < 2; w++) {
    for (size_t a1 = 0; a1 < 4; a1++) {
      for (size_t a = a1; a < 4; a++) {
        const double *const up = raw + hm_hh_raw_index(w, hm_hh_pair(a1, a), 0);
        const double *const lo = raw + hm_hh_raw_index(w, hm_hh_pair(a1, a), 1);
        const double complex u = up[0] + I * up[1], l = lo[0] + I * lo[1];
        Y[w][0][a1][a] = u + l;
        Y[w][1][a1][a] = u - l;
        Y[w][0][a][a1] = conj(u + l);
        Y[w][1][a][a1] = conj(u - l);
      }
    }
  }
  size_t k = 0;
  for (size_t b = 0; b < HM_HH_BLOCKS; b++) {
    for (size_t i = 0; i < hm_hh_block[b].n; i++) {
      // sink: gamma_5 Gamma_A = c_A s_A (Gamma = 1: c = 1, s = gamma_5; Gamma = i g5: c = i, s = 1)
      const size_t A = hm_hh_block[b].op[i];
      const size_t tA = A / 2, gA = A % 2;
      const double complex cA = (gA == 0) ? 1.0 : I;
      const size_t sA = (gA == 0) ? 1 : 0;
      for (size_t j = 0; j < hm_hh_block[b].n; j++) {
        // source: (Gamma_B gamma_5)_{beta beta} = n_B * weight (Gamma = 1: n = 1, weight
        // gamma_5[beta][beta], i.e. w = 1; Gamma = i g5: n = i, weight 1, i.e. w = 0)
        const size_t B = hm_hh_block[b].op[j];
        const size_t tB = B / 2, gB = B % 2;
        const double complex nB = (gB == 0) ? 1.0 : I;
        const size_t wB = (gB == 0) ? 1 : 0;
        double complex sum = 0.0;
        for (size_t F = 0; F < 2; F++) {
          for (size_t F1 = 0; F1 < 2; F1++) {
            for (size_t f = 0; f < 2; f++) {
              for (size_t f1 = 0; f1 < 2; f1++) {
                sum += T_t3[tB][F][F1] * t3_T[tA][f1][f] * Y[wB][sA][2 * F1 + f1][2 * F + f];
              }
            }
          }
        }
        out[k++] = -2.0 * creal(nB * cA * sum) / vol_fact;
      }
    }
  }
}

// contractions of the heavy-meson measurement for one spin dilution index beta: adds the sums
// over the local spatial sites of every local time slice t to corr_thr[thread][t][k]
// (k: see above) and the heavy-heavy sums to hh_thr[thread][t][k] (k: see HM_HH_RAW), i.e.
// per-thread partial sums. The signs and normalisations are applied after the sums over beta,
// threads and ranks.
// prop_eo[db][F][eo][f]: propagators of this beta (heavy doublet in the basis of
// https://arxiv.org/pdf/1005.2042.pdf), see heavy_correlators_measurement
static void heavy_mesons_contractions(double *const corr_thr, double *const hh_thr,
                                      spinor *prop_eo[2][2][2][2], const size_t beta) {
  const double g5_diag[4] = {+1.0, +1.0, -1.0, -1.0};  // diagonal of gamma_5 (chiral basis)
#ifdef TM_USE_OMP
#pragma omp parallel
#endif
  {
#ifdef TM_USE_OMP
    double *const acc = corr_thr + (size_t)omp_get_thread_num() * T * HM_N_CORR;
    double *const acc_hh = hh_thr + (size_t)omp_get_thread_num() * T * HM_HH_RAW;
#else
    double *const acc = corr_thr;
    double *const acc_hh = hh_thr;
#endif
    for (int t = 0; t < T; t++) {
      const int j = g_ipt[t][0][0][0];  // source and sink separated by "t"
      double sum[HM_N_CORR] = {0.0};
      double complex sum_hh[HM_HH_PAIRS][2] = {{0.0}};  // upper and lower components
      // static schedule: the same partition of the sites for a given number of threads
#ifdef TM_USE_OMP
#pragma omp for schedule(static) nowait
#endif
      for (int i = j; i < j + LX * LY * LZ; i++) {
        // the propagators are read directly from the even-odd fields: parity and index of the
        // lexicographic site i (as in convert_eo_to_lexic)
        const size_t eo = (g_lexic2eo[i] < (VOLUME + RAND) / 2) ? 0 : 1;
        const int ix = g_lexic2eosub[i];
        const spinor *const psi_u = &prop_eo[0][0][eo][0][ix];  // light: up flavor (F = f = 0)

        // light correlators
        spinor phi;
        sum[0] += _spinor_prod_re(*psi_u, *psi_u);
        _gamma0(phi, *psi_u);
        sum[1] += _spinor_prod_re(*psi_u, phi);
        _gamma5(phi, phi);
        sum[2] += _spinor_prod_im(*psi_u, phi);

        // heavy correlators:
        // g_{s2,s1} [S^h]_{s1,be} g_{be,be} [s^u*]_{s2,be}
        // the matrix g can be 1 or gamma_5
        for (size_t hi = 0; hi < 2; hi++) {
          for (size_t hj = 0; hj < 2; hj++) {
            // the scalar product <psi_u, g psi_h> depends only on g1 (g1 = 0: gamma_5 psi_h,
            // g1 = 1: psi_h), g2 only multiplies by g5_diag[beta]
            const spinor *const psi_h = &prop_eo[1][hj][eo][hi][ix];
            spinor g5_psi_h;
            _gamma5(g5_psi_h, *psi_h);
            double complex prod[2];
            _spinor_scalar_prod(prod[0], *psi_u, g5_psi_h);
            _spinor_scalar_prod(prod[1], *psi_u, *psi_h);
            for (size_t g1 = 0; g1 < 2; g1++) {
              for (size_t g2 = 0; g2 < 2; g2++) {
                // mixed g1 != g2: e_g1*e_g2 = i and Re(i*z) = -Im(z) (sign applied later)
                const double v = (g1 == g2) ? creal(prod[g1]) : cimag(prod[g1]);
                sum[hm_heavy_index(hi, hj, g1, g2)] += (g2 == 0) ? g5_diag[beta] * v : v;
              }
            }
          }
        }

        // heavy-heavy: products of the heavy propagators psi_a, a = 2 F + f, of this beta
        const spinor *psi[4];
        for (size_t a = 0; a < 4; a++) {
          psi[a] = &prop_eo[1][a / 2][eo][a % 2][ix];
        }
        for (size_t a1 = 0; a1 < 4; a1++) {
          for (size_t a = a1; a < 4; a++) {
            const size_t p = hm_hh_pair(a1, a);
            sum_hh[p][0] += colour_prod(&psi[a1]->s0, &psi[a]->s0) +
                            colour_prod(&psi[a1]->s1, &psi[a]->s1);
            sum_hh[p][1] += colour_prod(&psi[a1]->s2, &psi[a]->s2) +
                            colour_prod(&psi[a1]->s3, &psi[a]->s3);
          }
        }
      }
      for (size_t k = 0; k < HM_N_CORR; k++) {
        acc[t * HM_N_CORR + k] += sum[k];
      }
      // the sums over beta with the weights 1 and gamma_5[beta][beta]
      for (size_t p = 0; p < HM_HH_PAIRS; p++) {
        for (size_t h = 0; h < 2; h++) {
          for (size_t w = 0; w < 2; w++) {
            const double complex v = (w == 0) ? sum_hh[p][h] : g5_diag[beta] * sum_hh[p][h];
            double *const r = acc_hh + (size_t)t * HM_HH_RAW + hm_hh_raw_index(w, p, h);
            r[0] += creal(v);
            r[1] += cimag(v);
          }
        }
      }
    }
  }  // omp parallel
}

/******************************************************
 *
 * This routine computes the 4x4 matrix of K/D correlators <O^(h1,G1)(x) O^(h2,G2)(y)^+> (KD
 * lines), with O^(h,G) = sigma_h eps_G chibar_d G chi_h, G1 (sink), G2 (source) = 1, gamma5
 * (S, P) and h1 (sink), h2 (source) = c, s (eq. 18 and 20 of https://arxiv.org/pdf/1005.2042.pdf),
 * the light correlators (pi lines) and the connected heavy-heavy correlators (hh lines); see
 * doc/heavy_mesons.tex.
 *
 * i1, i2 = operator indices from the list of the operators in the input file.
 *
 ******************************************************/
void heavy_correlators_measurement(const int traj, const int id, const int ieo, const int i1,
                                   const int i2) {
  tm_stopwatch_push(&g_timers, __func__, "");  // timer for profiling

  // dummy spinors for the heavy doublet inversion (allocated below)
  spinor *phi1 = NULL, *phi2 = NULL;
  int t, t0;  // dummy indices
  float tmp;      // dummy variable

  // even-odd spinor fields for the light and heavy doublet correlators
  // INDICES: doublet, flavor projection, even-odd, flavor, position
  // (+ Dirac, color from the spinor struct), e.g. (prop_eo[db][F][eo][f][x])[alpha][c]
  // The correlators are sums over the spin dilution index beta: sources, inversions and
  // contractions are done for one beta at a time, so one set of sources and propagators
  // (D^{-1}*source) is reused for all beta.
  // Unused combinations are not allocated (NULL), see below.
  spinor *src_eo[2][2][2][2];
  spinor *prop_eo[2][2][2][2];

  FILE *ofs;                                // output file stream
  char filename[TM_OMEAS_FILENAME_LENGTH];  // file path

  /* building the stochastic propagator spinors needed for the correlators */

  // MPI_Barrier(MPI_COMM_WORLD);
  init_operators();  // initialize operators (if not already done)

  // selecting the operators i1 and i2 from the list of operators initialized before
  // (their types are checked by correlators_check_input)
  operator* optr1 = & operator_list[i1];  // light doublet
  operator* optr2 = & operator_list[i2];  // heavy c,s doublet
  // as in light_correlators_measurement: with AddDownPropagator = yes, op_invert would
  // additionally invert at -mu and return that propagator instead of the +mu one
  optr1->DownProp = 0;

  // allocating memory
  // Only the fields that are used are allocated (calloc: zero-initialised), the others are NULL:
  // light doublet: only the up flavor is inverted -> F = 0, f = 0
  phi1 = calloc(VOLUME / 2, sizeof(spinor));
  phi2 = calloc(VOLUME / 2, sizeof(spinor));
  for (size_t db = 0; db < 2; db++) {            // doublet: light or heavy
    for (size_t F = 0; F < 2; F++) {             // flavor dilution index
      for (size_t i_eo = 0; i_eo < 2; i_eo++) {  // even-odd index
        for (size_t i_f = 0; i_f < 2; i_f++) {   // flavor index of the doublet
          const bool used = (db == 1 || (F == 0 && i_f == 0));
          // these fields are passed to the inverters (sr*, prop*), whose Hopping_Matrix
          // exchanges the boundary into the field itself without halfspinor
          // -> they need the halo, i.e. VOLUMEPLUSRAND/2
          src_eo[db][F][i_eo][i_f] =
              used ? (spinor *)calloc(VOLUMEPLUSRAND / 2, sizeof(spinor)) : NULL;
          prop_eo[db][F][i_eo][i_f] =
              used ? (spinor *)calloc(VOLUMEPLUSRAND / 2, sizeof(spinor)) : NULL;
        }
      }
    }
  }

  // correlators (k: see hm_heavy_index), summed over beta per thread and local time slice
  // (corr_thr[thread][t][k]), then over the threads in thread order (deterministic for a given
  // number of threads) and with MPI over the ranks of each time slice; corr[t][k] holds all
  // global time slices on the rank that writes the output
#ifdef TM_USE_OMP
  const int nthreads = omp_num_threads;
#else
  const int nthreads = 1;
#endif
  double *corr_thr = calloc((size_t)nthreads * T * HM_N_CORR, sizeof(double));
  double *corr = calloc((size_t)g_nproc_t * T * HM_N_CORR, sizeof(double));
  // sum over the sources of corr relative to the source time slice, on the rank that writes the
  // output
  double *c_sum = calloc((size_t)g_nproc_t * T * HM_N_CORR, sizeof(double));
  // heavy-heavy: the same for the sums hh (see HM_HH_RAW) and the correlators C_AB (hh_c, c_sum_hh)
  double *hh_thr = calloc((size_t)nthreads * T * HM_HH_RAW, sizeof(double));
  double *hh = calloc((size_t)g_nproc_t * T * HM_HH_RAW, sizeof(double));
  double *hh_c = calloc((size_t)g_nproc_t * T * HM_HH, sizeof(double));
  double *c_sum_hh = calloc((size_t)g_nproc_t * T * HM_HH, sizeof(double));
  // work arrays of correlators_reduce (the larger of the two)
#ifdef TM_USE_MPI
  double *corr_loc = calloc(T * HM_HH_RAW, sizeof(double));  // sum over the threads
  double *corr_red = calloc(T * HM_HH_RAW, sizeof(double));  // ... and over the ranks of t
#else
  double *corr_loc = NULL, *corr_red = NULL;  // not needed without MPI
#endif

  // there are three modes of operation
  // 1) one single time-slice source (default)
  // 2) no_samples time-slice sources on random time-slices
  // 3) one sample on all time-slices
  int max_samples = measurement_list[id].all_time_slices ? 1 : measurement_list[id].no_samples;
  int max_time_slices =
      measurement_list[id].all_time_slices ? measurement_list[id].max_source_slice : 1;
  // the correlators are averaged over all n_sources sources
  const int n_sources = max_samples * max_time_slices;
  const int T_glob = g_nproc_t * T;
  for (int sample = 0; sample < max_samples; sample++) {
    for (int ts = 0; ts < max_time_slices; ts++) {
      tm_stopwatch_push(&g_timers, "single_sample_single_time_slice", "");  // timer for profiling
      // suffix of the source and propagator files
      char suffix[32];
      if (max_samples == 1 && max_time_slices == 1) {
        snprintf(suffix, sizeof(suffix), "%06d", traj);
      } else if (max_samples == 1 && max_time_slices > 1) {
        snprintf(suffix, sizeof(suffix), "t%03d.%06d", ts, traj);
      } else {
        snprintf(suffix, sizeof(suffix), "s%03d.%06d", sample, traj);
      }

      /* generate random timeslice */
      t0 = ts;
      if (!measurement_list[id].all_time_slices) {
        ranlxs(&tmp, 1);
        t0 = (int)(measurement_list[id].max_source_slice * tmp);
      }
#ifdef TM_USE_MPI
      MPI_Bcast(&t0, 1, MPI_INT, 0, MPI_COMM_WORLD);  // broadcast t0 to all the ranks
#endif
      if (g_debug_level > 1 && g_proc_id == 0) {
        printf("# timeslice set to %d (T=%d) for online measurement\n", t0, g_nproc_t * T);
        printf("# online measurements parameters: kappa = %.12f, mubar = %.12f, epsbar = %.12f\n",
               optr1->kappa, optr1->mubar, optr1->epsbar);
      }

      // the sums over beta start from zero for every sample / time slice
      for (size_t k = 0; k < (size_t)nthreads * T * HM_N_CORR; k++) {
        corr_thr[k] = 0.0;
      }
      for (size_t k = 0; k < (size_t)nthreads * T * HM_HH_RAW; k++) {
        hh_thr[k] = 0.0;
      }

      /* Sources, inversions and contractions, one spin dilution index beta at a time: the
         correlators are sums over beta, so one set of source and propagator fields is reused.
         Light and heavy doublet need the same noise. The source depends only on
         (t0, beta, sample, traj, seed): it is generated for the light doublet and the heavy
         doublet sources are built from it with the flavor dilution F = 0 -> (eta, 0),
         F = 1 -> (0, eta), where the zero components are taken from phi1, phi2. */
      const unsigned int seed_i = measurement_list[id].seed;  // has to be same seed
      char src_filename[TM_OMEAS_FILENAME_LENGTH];
      snprintf(src_filename, TM_OMEAS_FILENAME_LENGTH, "heavy_mesons_source.%s", suffix);
      // propagator files, the records are appended for every beta:
      // light: 4 records, beta = 0..3 (up flavor), as returned by op_invert (physical propagator)
      // heavy: 16 records, loop order beta = 0..3, F = 0..1 (source flavor), f = 0..1
      //        (sink flavor), basis of https://arxiv.org/pdf/1005.2042.pdf (index 0 = c, 1 = s),
      //        as returned by the doublet inverter (physical propagator / (2 kappa))
      char prop_filename_light[TM_OMEAS_FILENAME_LENGTH];
      char prop_filename_heavy[TM_OMEAS_FILENAME_LENGTH];
      snprintf(prop_filename_light, TM_OMEAS_FILENAME_LENGTH, "heavy_mesons_prop_light.%s", suffix);
      snprintf(prop_filename_heavy, TM_OMEAS_FILENAME_LENGTH, "heavy_mesons_prop_heavy.%s", suffix);
      for (size_t beta = 0; beta < 4; beta++) {  // spin dilution index
        tm_stopwatch_push(&g_timers, "sources_generation", "");
        eo_source_spinor_field_spin_diluted_oet_ts(src_eo[0][0][0][0], src_eo[0][0][1][0], t0,
                                                   beta, sample, traj, seed_i);
        tm_stopwatch_pop(&g_timers, 0, 1, "");

        // writing the sources: 4 records, one for each spin dilution index beta = 0..3.
        // The noise is the same for the light and heavy doublet (before the tau_2 rotation),
        // so only the light sources are written. Source time slice: t0.
        if (measurement_list[id].write_heavy_mesons_sources) {
          tm_stopwatch_push(&g_timers, "writing_sources", "");
          write_eo_spinor_field(src_filename, src_eo[0][0][0][0], src_eo[0][0][1][0], (beta > 0));
          tm_stopwatch_pop(&g_timers, 0, 1, "");
        }

        tm_stopwatch_push(&g_timers, "sources_rotation", "");
        // phi1, phi2 are the zero components here (and temporary fields of the propagator
        // rotation of the previous beta, see below)
        zero_spinor_field(phi1, VOLUME / 2);
        zero_spinor_field(phi2, VOLUME / 2);
        // heavy doublet: for each even-odd block, I multiply by (1 + i*tau_2)/sqrt(2)
        // the basis for the inversion should be the same as for the light
        // --> I will multiply later by the inverse, namely at the end of the inversion
        for (size_t i_eo = 0; i_eo < 2; i_eo++) {  // even-odd
          // (c,s) --> [(1-i*tau_2)/sqrt(2)] * (c,s), with (c,s) = (eta, 0) for F = 0 and
          // (0, eta) for F = 1
          mul_one_pm_itau2(src_eo[1][0][i_eo][0], src_eo[1][0][i_eo][1], src_eo[0][0][i_eo][0],
                           phi1, +1.0, VOLUME / 2);
          mul_one_pm_itau2(src_eo[1][1][i_eo][0], src_eo[1][1][i_eo][1], phi2,
                           src_eo[0][0][i_eo][0], +1.0, VOLUME / 2);
          // the propagator fields are the initial guess of the inversions (e.g. CG): start from
          // zero, not from the solution of the previous beta / sample / time slice
          zero_spinor_field(prop_eo[0][0][i_eo][0], VOLUME / 2);
          for (size_t F = 0; F < 2; F++) {
            for (size_t i_f = 0; i_f < 2; i_f++) {
              zero_spinor_field(prop_eo[1][F][i_eo][i_f], VOLUME / 2);
            }
          }
        }
        tm_stopwatch_pop(&g_timers, 0, 1, "");

        tm_stopwatch_push(&g_timers, "sources_inversion", "");
        /*
                assign the sources and propagator pointes for the operators
                these need to be know when calling the inverter() method */
        /* light doublet */

        // up

        // sources
        optr1->sr0 = src_eo[0][0][0][0];
        optr1->sr1 = src_eo[0][0][1][0];

        // propagators
        optr1->prop0 = prop_eo[0][0][0][0];
        optr1->prop1 = prop_eo[0][0][1][0];

        optr1->inverter(i1, 0, 0);  // inversion for the up flavor

        // PLEASE KEEP THESE LINES COMMENTED, MAY BE USEFUL IN THE FUTURE
        // // inversion of the light doublet only inverts the up block (the operator is
        // // diagonal in flavor) down components in flavor will be empty
        // // (the light f = 1 fields are not allocated, see the allocation above)
        // optr1->DownProp = 1;

        // // sources
        // optr1->sr0 = src_eo[0][0][0][1];
        // optr1->sr1 = src_eo[0][0][1][1];
        // // propagator
        // optr1->prop0 = prop_eo[0][0][0][1];
        // optr1->prop1 = prop_eo[0][0][1][1];

        // optr1->inverter(i1, 0, 0);  // inversion for the down

        // optr1->DownProp = 0;        // restoring to default

        /* heavy doublet */
        for (size_t F = 0; F < 2; F++) {  // flavor projection index

          optr2->sr0 = src_eo[1][F][0][0];
          optr2->sr1 = src_eo[1][F][1][0];
          optr2->sr2 = src_eo[1][F][0][1];
          optr2->sr3 = src_eo[1][F][1][1];

          optr2->prop0 = prop_eo[1][F][0][0];
          optr2->prop1 = prop_eo[1][F][1][0];
          optr2->prop2 = prop_eo[1][F][0][1];
          optr2->prop3 = prop_eo[1][F][1][1];

          const int no_flavours = SourceInfo.no_flavours;
          SourceInfo.no_flavours = 1;            // only for the heavy
          optr2->inverter(i2, 0, 0);             // inversion for both flavor components
          SourceInfo.no_flavours = no_flavours;  // reset to previous value
        }
        tm_stopwatch_pop(&g_timers, 0, 1, "");

        tm_stopwatch_push(&g_timers, "propagators_rotations", "");
        // conclude the change of basis for the heavy doublet
        for (size_t F = 0; F < 2; F++) {             // flavor projection index
          for (size_t i_eo = 0; i_eo < 2; i_eo++) {  // even-odd
            // (c,s) --> [(1-i*tau_2)/sqrt(2)] * (c,s)
            // stored temporarely in phi1, phi2
            mul_one_pm_itau2(phi1, phi2, prop_eo[1][F][i_eo][0], prop_eo[1][F][i_eo][1], -1.0,
                             VOLUME / 2);

            assign(prop_eo[1][F][i_eo][0], phi1, VOLUME / 2);
            assign(prop_eo[1][F][i_eo][1], phi2, VOLUME / 2);
          }
        }
        tm_stopwatch_pop(&g_timers, 0, 1, "");

        // writing the propagators of this beta (file contents: see above)
        if (measurement_list[id].write_heavy_mesons_props) {
          tm_stopwatch_push(&g_timers, "writing_propagators", "");
          write_eo_spinor_field(prop_filename_light, prop_eo[0][0][0][0], prop_eo[0][0][1][0],
                                (beta > 0));
          for (size_t F = 0; F < 2; F++) {
            for (size_t i_f = 0; i_f < 2; i_f++) {
              write_eo_spinor_field(prop_filename_heavy, prop_eo[1][F][0][i_f],
                                    prop_eo[1][F][1][i_f], (beta > 0 || F > 0 || i_f > 0));
            }
          }
          tm_stopwatch_pop(&g_timers, 0, 1, "");
        }

        /*
                Now that I have the propagators of this beta (all in the basis of
                https://arxiv.org/pdf/1005.2042.pdf) I can add their contribution to the
                correlators of eq. (20)
        */
        tm_stopwatch_push(&g_timers, "contractions", "");
        heavy_mesons_contractions(corr_thr, hh_thr, prop_eo, beta);
        tm_stopwatch_pop(&g_timers, 0, 1, "");
      }  // beta

      tm_stopwatch_push(&g_timers, "contractions", "");
      // sums over the threads and ranks, gathered on the rank that writes the output
      correlators_reduce(corr_thr, nthreads, HM_N_CORR, corr_loc, corr_red, corr);
      correlators_reduce(hh_thr, nthreads, HM_HH_RAW, corr_loc, corr_red, hh);
      tm_stopwatch_pop(&g_timers, 0, 1, "");

      /* normalise and add everything to the sum over the sources */
      if (g_mpi_time_rank == 0 && g_proc_coords[0] == 0) {
        const double vol_fact = (g_nproc_x * LX) * (g_nproc_y * LY) * (g_nproc_z * LZ);
        // the operators are defined in the basis of https://arxiv.org/pdf/1005.2042.pdf
        // Oc1 = -  bar_chi^d Id chi^c    hi=0   g1=0
        // Oc5 = -i bar_chi^d g5 chi^c    hi=0   g1=1
        // Os1 = +  bar_chi^d Id chi^s    hi=1   g1=0
        // Os5 = +i bar_chi^d g5 chi^s    hi=1   g1=1
        // each operator has a prefactor s_h*e_g with s_c=-1, s_s=1 and e_g1=1, e_g5=i
        // the dagger of the operator do not produce any extra sing but there is a -1 fermionic
        // loop sign -1 * s_hi * s_hj * e_g1 * e_g2
        // (the signs are +-1, so applying them after the summation is exact)
        const int sign_hihj[2][2] = {{1, -1}, {-1, 1}};  // sign for the heavy doublet
        // mixed g1 != g2 e_g1*e_g2 = i and Re(i*z) = -Im(z) -> sign -1 with cimag
        const int sign_g1g2[2][2] = {{1, -1}, {-1, -1}};  // sign for the gamma matrices
        // normalisation C_phys / (2 kappa_q1 kappa_q2) (see write_correlator_header): the heavy
        // propagator is the physical one / (2 kappa of operator i2), so the heavy-light sums are
        // divided by the kappa of the light operator i1 only
        for (t = 0; t < T_glob; t++) {
          double *const c = corr + (size_t)t * HM_N_CORR;
          c[0] = +c[0] / vol_fact / 2.0 / optr1->kappa / optr1->kappa;
          c[1] = -c[1] / vol_fact / 2.0 / optr1->kappa / optr1->kappa;
          c[2] = +c[2] / vol_fact / 2.0 / optr1->kappa / optr1->kappa;
          for (size_t hi = 0; hi < 2; hi++) {
            for (size_t hj = 0; hj < 2; hj++) {
              for (size_t g1 = 0; g1 < 2; g1++) {
                for (size_t g2 = 0; g2 < 2; g2++) {
                  const size_t k = hm_heavy_index(hi, hj, g1, g2);
                  c[k] = -1 * (sign_hihj[hi][hj] * sign_g1g2[g1][g2] * c[k]) / vol_fact /
                         optr1->kappa;
                }
              }
            }
          }
        }

        // relative to the source time slice t0
        add_to_sum_over_sources(c_sum, corr, HM_N_CORR, t0, T_glob, (sample == 0 && ts == 0));

        // heavy-heavy
        for (t = 0; t < T_glob; t++) {
          heavy_mesons_hh(hh + (size_t)t * HM_HH_RAW, hh_c + (size_t)t * HM_HH, vol_fact);
        }
        add_to_sum_over_sources(c_sum_hh, hh_c, HM_HH, t0, T_glob, (sample == 0 && ts == 0));
      }

      tm_stopwatch_pop(&g_timers, 0, 1, "");
    }  // for(max_time_slices)
  }  // for(max_samples)

  /* write the averages over the sources into the self-describing file heavy_mesons.<traj> */
  if (g_mpi_time_rank == 0 && g_proc_coords[0] == 0) {
    const int ops[2] = {i1, i2};
    const char *const roles[2] = {"light", "heavy"};
    static const char *const definitions[] = {
        "interpolators (twisted basis): P = chibar i gamma_5 chi, S = chibar chi, A0 = chibar "
        "gamma_0 gamma_5 chi, V0 = chibar gamma_0 chi",
        "pi = dbar u: sink P, A0, V0 and source P, Re <P P^+>, Re -i<A0 P^+>, Re <V0 P^+> as "
        "onlinemeas types 1, 2, 6 (same estimators), from the spin-diluted source of this "
        "measurement",
        "KD = dbar h, h = c, s: S_h = sigma_h dbar h, P_h = sigma_h dbar i g5 h, sigma_c = -1, "
        "sigma_s = +1, heavy doublet in the basis of doc/heavy_mesons.tex",
        "hh = connected chibar G chi of the heavy doublet chi = (c, s): S_T = chibar T chi, P_T = "
        "chibar i g5 T chi, T = 1, tau_1, tau_2, tau_3 (tokens 1, t1, t2, t3)",
        "hh blocks of the exact symmetries P x tau_3 and C (doc/heavy_mesons.tex), in file order: "
        "{S_1 P_t1 S_t3} {P_1 S_t1 P_t3} {S_t2} {P_t2}, each the full matrix (sink outer); the "
        "entries between the blocks vanish and are not written",
        NULL};
    snprintf(filename, TM_OMEAS_FILENAME_LENGTH, "heavy_mesons.%06d", traj);
    ofs = fopen(filename, "w");
    write_correlator_header(ofs, "Heavy meson correlators (HeavyMesons)", id, traj, n_sources,
                            "C_phys / (2 kappa_q1 kappa_q2) as onlinemeas, with C_phys = "
                            "sum_{x,y} <O(x,t0+t) O(y,t0)^+> / V_s for the propagators of D_W + "
                            "m_0 + i mu gamma_5 (light) and D_W + m_0 + i mu_sigma gamma_5 tau_1 + "
                            "mu_delta tau_3 (heavy)",
                            2, ops, roles, definitions);

    // light correlators Re <P P^+>, Re -i<A0 P^+>, Re <V0 P^+> (onlinemeas types 1, 2, 6)
    static const char *const light_sink[HM_LIGHT] = {"P", "A0", "V0"};
    for (size_t k = 0; k < HM_LIGHT; k++) {
      write_labelled_correlator(ofs, "pi", i1, i1, light_sink[k], "P", c_sum + k, HM_N_CORR,
                                n_sources, T_glob);
    }

    // heavy-light 4x4 matrix: sink (hi, g1) and source (hj, g2), each in the order S_c, P_c,
    // S_s, P_s
    static const char *const hl_operator[2][2] = {{"S_c", "P_c"}, {"S_s", "P_s"}};  // [h][g]
    for (size_t hi = 0; hi < 2; hi++) {
      for (size_t g1 = 0; g1 < 2; g1++) {
        for (size_t hj = 0; hj < 2; hj++) {
          for (size_t g2 = 0; g2 < 2; g2++) {
            write_labelled_correlator(ofs, "KD", i2, i1, hl_operator[hi][g1], hl_operator[hj][g2],
                                      c_sum + hm_heavy_index(hi, hj, g1, g2), HM_N_CORR,
                                      n_sources, T_glob);
          }
        }
      }
    }

    // heavy-heavy: the blocks one after another, each the full matrix with sink A (outer) and
    // source B, in the order of heavy_mesons_hh
    size_t k = 0;
    for (size_t b = 0; b < HM_HH_BLOCKS; b++) {
      for (size_t i = 0; i < hm_hh_block[b].n; i++) {
        for (size_t j = 0; j < hm_hh_block[b].n; j++) {
          write_labelled_correlator(ofs, "hh", i2, i2, hm_hh_operator[hm_hh_block[b].op[i]],
                                    hm_hh_operator[hm_hh_block[b].op[j]], c_sum_hh + k, HM_HH,
                                    n_sources, T_glob);
          k++;
        }
      }
    }
    fclose(ofs);
  }

  // freeing up memory
  for (size_t db = 0; db < 2; db++) {            // doublet: light or heavy
    for (size_t F = 0; F < 2; F++) {             // flavor dilution index
      for (size_t i_eo = 0; i_eo < 2; i_eo++) {  // even-odd index
        for (size_t i_f = 0; i_f < 2; i_f++) {   // flavor index of the doublet
          free(src_eo[db][F][i_eo][i_f]);
          free(prop_eo[db][F][i_eo][i_f]);
        }
      }
    }
  }

  free(phi1);
  free(phi2);
  free(corr_thr);
  free(corr);
  free(c_sum);
  free(hh_thr);
  free(hh);
  free(hh_c);
  free(c_sum_hh);
#ifdef TM_USE_MPI
  free(corr_loc);
  free(corr_red);
#endif

  tm_stopwatch_pop(&g_timers, 0, 1, "");

  return;
}

// contractions of the OS-meson measurement: adds the sums over the local spatial sites of every
// local time slice t to corr_thr[thread][t][l], l = 0..n_corr-1, i.e. per-thread partial sums
// (signs and normalisations are applied after the sums over the threads and ranks).
// Even-odd fields (index 0: even, 1: odd), see os_mesons_measurement:
//   OS quark (n_corr = OS_N_CORR): psi_a, psi_b, phi_b = psi_u, psi_s, phi_s: K, K0, eta_s, ssbarp
//   D_s (n_corr = OS_N_DS):         psi_a, psi_b, phi_b = psi_s, psi_c, phi_c: Ds, Ds0
static void os_mesons_contractions(double *const corr_thr, const size_t n_corr,
                                   spinor *const psi_a[2], spinor *const psi_b[2],
                                   spinor *const phi_b[2]) {
#ifdef TM_USE_OMP
#pragma omp parallel
#endif
  {
#ifdef TM_USE_OMP
    double *const acc = corr_thr + (size_t)omp_get_thread_num() * T * n_corr;
#else
    double *const acc = corr_thr;
#endif
    for (int t = 0; t < T; t++) {
      const int j = g_ipt[t][0][0][0];  // source and sink separated by "t"
      double sum[OS_N_CORR] = {0.0};
      // static schedule: the same partition of the sites for a given number of threads
#ifdef TM_USE_OMP
#pragma omp for schedule(static) nowait
#endif
      for (int i = j; i < j + LX * LY * LZ; i++) {
        // parity and index of the lexicographic site i (as in convert_eo_to_lexic)
        const size_t eo = (g_lexic2eo[i] < (VOLUME + RAND) / 2) ? 0 : 1;
        const int ix = g_lexic2eosub[i];
        const spinor *const a = &psi_a[eo][ix];
        const spinor *const b = &psi_b[eo][ix];
        spinor g5_phi;
        _gamma5(g5_phi, phi_b[eo][ix]);
        // real parts of the scalar products; eta_s uses Re(phi^+ g5 psi_s) = Re(psi_s^+ g5 phi)
        sum[0] += _spinor_prod_re(*a, *b);      // K+- (Ds)
        sum[1] += _spinor_prod_re(*a, g5_phi);  // K0 (Ds0)
        if (n_corr == OS_N_CORR) {
          sum[2] += _spinor_prod_re(*b, g5_phi);  // eta_s (connected)
          sum[3] += _spinor_prod_re(*b, *b);      // s-sbar'
        }
      }
      for (size_t l = 0; l < n_corr; l++) {
        acc[t * n_corr + l] += sum[l];
      }
    }
  }  // omp parallel
}


/******************************************************
 *
 * Osterwalder-Seiler (OS) meson correlators, see the OS paper:
 * K. Ottnad et al., Nucl. Phys. B 896 (2015) 470, eqs. (4), (5), (7)
 *
 * One OS strange valence quark per operator in OSMesonsStrangeOperators and one OS charm
 * valence quark per operator in OSMesonsCharmOperators (the OS quarks, see os_flavour). Both are
 * computed in the same way; written below for strange (for charm: s -> c and K, K0, eta_s,
 * ssbarp -> D, D0, eta_c, ccbarp). Twisted mass D_q = D_W + m_0 + i mu_q gamma_5: s with +mu_s
 * and s' with -mu_s, where 2*kappa*mu_s is the 2KappaMu of the operator (same sign as the light
 * quark, see os_mesons_check_input). The source
 * xi (time slice t0, undiluted) and the light propagator psi_u = D_u^{-1} xi (light operator 0,
 * +mu_l) of the light measurement are reused (one-end trick, the d quark (-mu_l) enters via
 * gamma_5 hermiticity: D_d^{-1} = g5 (D_u^{-1})^+ g5).
 * Per OS quark two inversions:
 *   psi_s = D_s^{-1} xi,  phi_s = D_s'^{-1} gamma_5 xi
 * (as returned by op_invert, i.e. physical propagators). At maximal twist the pseudoscalar
 * densities of the physical basis are pseudoscalar densities in the twisted basis for (d, s) and
 * (s', s), and scalar densities for (d, s') and (s'', s), which gives the correlators
 * <O(x) O(y)^+> with the operator O at the sink (Re: the imaginary parts are lattice artefacts
 * and are dropped, see the OS paper)
 *   l = 0 K      (dbar   i g5 s):  + Re sum_x psi_u^+ psi_s
 *   l = 1 K0     (dbar   i g5 s'): - Re sum_x psi_u^+ g5 phi_s
 *   l = 2 eta_s  (s''bar i g5 s, connected only):
 *                                  - Re sum_x psi_s^+ g5 phi_s
 *   l = 3 ssbarp (s'bar  i g5 s):  + sum_x psi_s^+ psi_s
 * each divided by 2 kappa_q1 kappa_q2 V_s (V_s: spatial volume; normalisation of all correlator
 * files, see write_correlator_header), with the kappa of the strange operator for s, s' and of
 * operator 0 for d. With s = a copy of the light operator, K and ssbarp equal Cpp (onlinemeas
 * type 1) and K0 and eta_s are the connected neutral pion.
 * With strange and charm quarks, also the D_s correlators of every pair of a charm and a strange
 * quark: the K, K0 contractions with s' in the role of d (psi_u -> psi_s) and c in the role of s
 * (psi_c = D_c^{-1} xi, phi_c = D_c'^{-1} gamma_5 xi), no further inversions,
 *   l = 0 Ds     (s'bar  i g5 c):  + Re sum_x psi_s^+ psi_c
 *   l = 1 Ds0    (s'bar  i g5 c'): - Re sum_x psi_s^+ g5 phi_c
 * divided by 2 kappa_c kappa_s V_s. For them psi_s of every strange quark is kept until the charm
 * quarks (one spinor field per strange quark).
 * The correlators of this source (time slice t0) are added to the sums over the sources c_sum_os
 * (see os_ds_offset; time t relative to the source time slice; first = true: first source), on the
 * rank that writes the output; their averages are written by os_mesons_write into
 * os_mesons.<traj>. The source and propagator files of this source are os_mesons_*.<suffix>.
 *
 ******************************************************/
static void os_mesons_measurement(const int id, const char *const suffix, const int t0,
                                  spinor *const xi[2], spinor *const psi_u[2],
                                  double *const c_sum_os, const bool first) {
  tm_stopwatch_push(&g_timers, __func__, "");
  const measurement *const meas = &measurement_list[id];
  const double kappa_l = operator_list[0].kappa;
  const int T_glob = g_nproc_t * T;
  char filename[TM_OMEAS_FILENAME_LENGTH];

  // source gamma_5 xi of s' and the OS propagators: passed to the inverters, whose
  // Hopping_Matrix exchanges the boundary into the field itself without halfspinor
  // -> they need the halo, i.e. VOLUMEPLUSRAND/2 (calloc: zero-initialised)
  spinor *g5_xi[2], *psi_s[2], *phi_s[2];
  for (int i_eo = 0; i_eo < 2; i_eo++) {
    g5_xi[i_eo] = calloc(VOLUMEPLUSRAND / 2, sizeof(spinor));
    psi_s[i_eo] = calloc(VOLUMEPLUSRAND / 2, sizeof(spinor));
    phi_s[i_eo] = calloc(VOLUMEPLUSRAND / 2, sizeof(spinor));
    gamma5(g5_xi[i_eo], xi[i_eo], VOLUME / 2);
  }
  // D_s (strange and charm quarks): psi_s of every strange quark, kept for the charm quarks
  const int n_s = meas->no_os_strange_operators;
  const bool with_ds = (n_s > 0 && meas->no_os_charm_operators > 0);
  spinor *(*psi_s_kept)[2] = with_ds ? calloc((size_t)n_s, sizeof(*psi_s_kept)) : NULL;
  for (int k = 0; with_ds && k < n_s; k++) {
    for (int i_eo = 0; i_eo < 2; i_eo++) {
      psi_s_kept[k][i_eo] = calloc(VOLUMEPLUSRAND / 2, sizeof(spinor));
    }
  }
#ifdef TM_USE_OMP
  const int nthreads = omp_get_max_threads();
#else
  const int nthreads = 1;
#endif
  double *corr_thr = calloc((size_t)nthreads * T * OS_N_CORR, sizeof(double));
  double *corr = calloc((size_t)g_nproc_t * T * OS_N_CORR, sizeof(double));
  // work arrays of correlators_reduce
#ifdef TM_USE_MPI
  double *corr_loc = calloc(T * OS_N_CORR, sizeof(double));  // sum over the threads
  double *corr_red = calloc(T * OS_N_CORR, sizeof(double));  // ... and over the ranks of t
#else
  double *corr_loc = NULL, *corr_red = NULL;  // not needed without MPI
#endif

  // source (time slice t0) and light propagator: one record each
  if (meas->write_os_mesons_sources) {
    tm_stopwatch_push(&g_timers, "writing_sources", "");
    snprintf(filename, TM_OMEAS_FILENAME_LENGTH, "os_mesons_source.%s", suffix);
    write_eo_spinor_field(filename, xi[0], xi[1], 0);
    tm_stopwatch_pop(&g_timers, 0, 1, "");
  }
  if (meas->write_os_mesons_props) {
    tm_stopwatch_push(&g_timers, "writing_propagators", "");
    snprintf(filename, TM_OMEAS_FILENAME_LENGTH, "os_mesons_prop_light.%s", suffix);
    write_eo_spinor_field(filename, psi_u[0], psi_u[1], 0);
    tm_stopwatch_pop(&g_timers, 0, 1, "");
  }

  for (int k = 0; k < os_no_quarks(meas); k++) {
    const int i_op = os_quark_operator(meas, k);
    const char *const name = os_flavour[os_quark_flavour(meas, k)].name;
    // propagator psi_s of this OS quark (kept for the D_s if it is a strange quark)
    spinor *const *const psi = (with_ds && k < n_s) ? psi_s_kept[k] : psi_s;
    operator* const optr = & operator_list[i_op];
    const double mu_s = optr->mu;
    if (g_debug_level > 1 && g_proc_id == 0) {
      printf("# OS %s quark operator %d: kappa = %.12f, mu = %.12f (%c), %.12f (%c')\n", name,
             i_op, optr->kappa, mu_s / 2. / optr->kappa, name[0], -mu_s / 2. / optr->kappa,
             name[0]);
    }
    // the settings of the operator are restored after the inversions
    const int down_prop = optr->DownProp;
    spinor *const sr0 = optr->sr0, *const sr1 = optr->sr1;
    spinor *const prop0 = optr->prop0, *const prop1 = optr->prop1;
    // with AddDownPropagator = yes, op_invert would additionally invert at -mu and return that
    // propagator instead of the +mu one
    optr->DownProp = 0;

    tm_stopwatch_push(&g_timers, "inversions", "");
    // the propagator fields are the initial guess of the inversions (e.g. CG): start from zero
    for (int i_eo = 0; i_eo < 2; i_eo++) {
      zero_spinor_field(psi[i_eo], VOLUME / 2);
      zero_spinor_field(phi_s[i_eo], VOLUME / 2);
    }
    // s (+mu_s) on xi
    optr->sr0 = xi[0];
    optr->sr1 = xi[1];
    optr->prop0 = psi[0];
    optr->prop1 = psi[1];
    optr->inverter(i_op, 0, 0);
    // s' (-mu_s) on gamma_5 xi (as for AddDownPropagator = yes in op_invert, the deflation
    // subspace has to be updated when mu changes)
    optr->mu = -mu_s;
    dfl_subspace_updated = 1;
    optr->sr0 = g5_xi[0];
    optr->sr1 = g5_xi[1];
    optr->prop0 = phi_s[0];
    optr->prop1 = phi_s[1];
    optr->inverter(i_op, 0, 0);
    optr->mu = mu_s;
    dfl_subspace_updated = 1;
    tm_stopwatch_pop(&g_timers, 0, 1, "");

    optr->DownProp = down_prop;
    optr->sr0 = sr0;
    optr->sr1 = sr1;
    optr->prop0 = prop0;
    optr->prop1 = prop1;

    // OS propagators: 2 records, psi_s (s on xi) and phi_s (s' on gamma_5 xi)
    if (meas->write_os_mesons_props) {
      tm_stopwatch_push(&g_timers, "writing_propagators", "");
      snprintf(filename, TM_OMEAS_FILENAME_LENGTH, "os_mesons_prop_%s.op%02d.%s", name, i_op,
               suffix);
      write_eo_spinor_field(filename, psi[0], psi[1], 0);
      write_eo_spinor_field(filename, phi_s[0], phi_s[1], 1);
      tm_stopwatch_pop(&g_timers, 0, 1, "");
    }

    tm_stopwatch_push(&g_timers, "contractions", "");
    for (size_t l = 0; l < (size_t)nthreads * T * OS_N_CORR; l++) {
      corr_thr[l] = 0.0;
    }
    os_mesons_contractions(corr_thr, OS_N_CORR, psi_u, psi, phi_s);
    correlators_reduce(corr_thr, nthreads, OS_N_CORR, corr_loc, corr_red, corr);
    tm_stopwatch_pop(&g_timers, 0, 1, "");

    /* normalise and add everything to the sums over the sources */
    const double vol_fact = (g_nproc_x * LX) * (g_nproc_y * LY) * (g_nproc_z * LZ);
    const double kappa_s = optr->kappa;
    if (g_mpi_time_rank == 0 && g_proc_coords[0] == 0) {
      // sign and the kappa of the two quarks of each correlator (see above)
      const double sign[OS_N_CORR] = {+1.0, -1.0, -1.0, +1.0};
      const double kappa_q[OS_N_CORR] = {kappa_l, kappa_l, kappa_s, kappa_s};
      for (int t = 0; t < T_glob; t++) {
        for (size_t l = 0; l < OS_N_CORR; l++) {
          double *const c = &corr[(size_t)t * OS_N_CORR + l];
          *c = sign[l] * *c / vol_fact / 2.0 / kappa_q[l] / kappa_s;
        }
      }

      // relative to the source time slice t0
      add_to_sum_over_sources(c_sum_os + (size_t)k * T_glob * OS_N_CORR, corr, OS_N_CORR, t0,
                              T_glob, first);
    }

    // D_s of this charm quark (psi_c = psi, phi_c = phi_s) with every strange quark k_s
    for (int k_s = 0; with_ds && k >= n_s && k_s < n_s; k_s++) {
      tm_stopwatch_push(&g_timers, "contractions", "");
      for (size_t l = 0; l < (size_t)nthreads * T * OS_N_DS; l++) {
        corr_thr[l] = 0.0;
      }
      os_mesons_contractions(corr_thr, OS_N_DS, psi_s_kept[k_s], psi, phi_s);
      correlators_reduce(corr_thr, nthreads, OS_N_DS, corr_loc, corr_red, corr);
      tm_stopwatch_pop(&g_timers, 0, 1, "");
      if (g_mpi_time_rank == 0 && g_proc_coords[0] == 0) {
        const double kappa_k_s = operator_list[os_quark_operator(meas, k_s)].kappa;
        const double sign[OS_N_DS] = {+1.0, -1.0};
        for (int t = 0; t < T_glob; t++) {
          for (size_t l = 0; l < OS_N_DS; l++) {
            double *const c = &corr[(size_t)t * OS_N_DS + l];
            *c = sign[l] * *c / vol_fact / 2.0 / kappa_k_s / kappa_s;
          }
        }
        add_to_sum_over_sources(c_sum_os + os_ds_offset(meas, k - n_s, k_s, T_glob), corr,
                                OS_N_DS, t0, T_glob, first);
      }
    }
  }  // OS quarks

  for (int i_eo = 0; i_eo < 2; i_eo++) {
    free(g5_xi[i_eo]);
    free(psi_s[i_eo]);
    free(phi_s[i_eo]);
  }
  for (int k = 0; with_ds && k < n_s; k++) {
    free(psi_s_kept[k][0]);
    free(psi_s_kept[k][1]);
  }
  free(psi_s_kept);
  free(corr_thr);
  free(corr);
#ifdef TM_USE_MPI
  free(corr_loc);
  free(corr_red);
#endif
  tm_stopwatch_pop(&g_timers, 0, 1, "");
}

// writes the averages over n_sources sources of the OS-meson correlators of the correlator
// measurement id (sums c_sum_os, see os_mesons_measurement) into the self-describing file
// os_mesons.<traj> on the rank that writes the output: per OS quark (strange operators, then charm
// operators, each in input order) the lines of K, K0, eta_s and ssbarp (D, D0, eta_c and ccbarp),
// then per pair of a charm and a strange operator (charm in the outer loop) the lines of Ds, Ds0
static void os_mesons_write(const int id, const int traj, const double *const c_sum_os,
                            const int n_sources) {
  if (g_mpi_time_rank != 0 || g_proc_coords[0] != 0) {
    return;
  }
  const measurement *const meas = &measurement_list[id];
  const int T_glob = g_nproc_t * T;
  // operators: the light quark and the OS quarks
  int ops[1 + max_no_os_strange_operators + max_no_os_charm_operators] = {0};
  const char *roles[1 + max_no_os_strange_operators + max_no_os_charm_operators] = {"light"};
  for (int k = 0; k < os_no_quarks(meas); k++) {
    ops[1 + k] = os_quark_operator(meas, k);
    roles[1 + k] = os_flavour[os_quark_flavour(meas, k)].name;
  }
  // definitions of the interpolators and of the labels of the flavours that are measured
  const char *definitions[5] = {"interpolators (twisted basis): P = chibar i gamma_5 chi, S = "
                                "chibar chi"};
  int n_def = 1;
  if (meas->no_os_strange_operators > 0) {
    definitions[n_def++] = os_flavour[OS_STRANGE].definition;
  }
  if (meas->no_os_charm_operators > 0) {
    definitions[n_def++] = os_flavour[OS_CHARM].definition;
  }
  if (meas->no_os_strange_operators > 0 && meas->no_os_charm_operators > 0) {
    definitions[n_def++] = "Ds = s'bar i g5 c, Ds0 = s'bar i g5 c' (physical basis, see "
                           "doc/os_mesons.tex)";
  }
  definitions[n_def] = NULL;
  // twisted-basis interpolator (sink = source) and lighter quark of the correlators l
  static const char *const interpolator[OS_N_CORR] = {"P", "S", "S", "P"};
  const bool with_light[OS_N_CORR] = {true, true, false, false};

  char filename[TM_OMEAS_FILENAME_LENGTH];
  snprintf(filename, TM_OMEAS_FILENAME_LENGTH, "os_mesons.%06d", traj);
  FILE *ofs = fopen(filename, "w");
  write_correlator_header(ofs, "OS meson correlators (OSMesons)", id, traj, n_sources,
                          "C_phys / (2 kappa_q1 kappa_q2) as onlinemeas type 1, with C_phys = "
                          "sum_{x,y} <O(x,t0+t) O(y,t0)^+> / V_s for the propagators of "
                          "D_W + m_0 + i mu gamma_5",
                          1 + os_no_quarks(meas), ops, roles, definitions);
  for (int k = 0; k < os_no_quarks(meas); k++) {
    const int i_op = os_quark_operator(meas, k);
    const char *const *const label = os_flavour[os_quark_flavour(meas, k)].label;
    for (size_t l = 0; l < OS_N_CORR; l++) {
      write_labelled_correlator(ofs, label[l], i_op, with_light[l] ? 0 : i_op, interpolator[l],
                                interpolator[l], c_sum_os + (size_t)k * T_glob * OS_N_CORR + l,
                                OS_N_CORR, n_sources, T_glob);
    }
  }
  // D_s: q1 = charm, q2 = strange operator
  static const char *const ds_label[OS_N_DS] = {"Ds", "Ds0"};
  for (int k_c = 0; k_c < meas->no_os_charm_operators; k_c++) {
    for (int k_s = 0; k_s < meas->no_os_strange_operators; k_s++) {
      for (size_t l = 0; l < OS_N_DS; l++) {
        write_labelled_correlator(ofs, ds_label[l], meas->os_charm_operators[k_c],
                                  meas->os_strange_operators[k_s], interpolator[l],
                                  interpolator[l],
                                  c_sum_os + os_ds_offset(meas, k_c, k_s, T_glob) + l, OS_N_DS,
                                  n_sources, T_glob);
      }
    }
  }
  fclose(ofs);
}

void correlators_measurement(const int traj, const int id, const int ieo) {
  // input checked at the start (init_measurements), again here without warnings since it may have
  // been changed in the meantime (hmc.reread)
  correlators_check_input(id, false);
  if (ranlxs_init == 0) {
    rlxs_init(1, 123456);  // initializing random number generator RANLUX
  }
  if (measurement_list[id].measure_heavy_mesons == 1) {
    // The heavy and the light measurement draw their source time slices from the same ranlxs
    // stream. Its state is restored after the heavy measurement, so that the light (and OS)
    // measurement and all later draws (e.g. PIONNORM, later trajectories) do not depend on
    // HeavyMesons. Heavy and light use the same t0 per sample, but different noise (seed in
    // eo_source_spinor_field_spin_diluted_oet_ts).
    int *const rlxs_state = malloc(rlxs_size() * sizeof(int));
    if (rlxs_state == NULL) {
      fatal_error("Memory allocation for the ranlxs state failed", "correlators_measurement");
    }
    rlxs_get(rlxs_state);
    const int i1 = 0, i2 = 1;  // light quark and heavy doublet operators
    heavy_correlators_measurement(traj, id, ieo, i1, i2);
    rlxs_reset(rlxs_state);
    free(rlxs_state);
  }

  light_correlators_measurement(traj, id, ieo);
}
