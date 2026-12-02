/***********************************************************************
 *
 * Copyright (C) 2008 Carsten Urbach
 *
 * Adapted from monomial.h by Florian Burger 2009/12/16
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
#ifndef _MEASUREMENTS_H
#define _MEASUREMENTS_H

#define max_no_measurements 20
// maximal number of OS strange and of OS charm quark operators of one correlator measurement
#define max_no_os_strange_operators 16
#define max_no_os_charm_operators 16

/* Give the measurement types an unambiguous ID*/
enum MEAS_TYPE { ONLINE, PIONNORM, POLYAKOV, ORIENTED_PLAQUETTES, GRADIENT_FLOW };

typedef struct {
  enum MEAS_TYPE type;
  int initialised;
  int id;

  /* frequency of the measurement */
  int freq;
  /* for maximal iterations in inversions for correlators */
  int max_iter;
  /* for polyakov loop */
  int direction;

  // random seed
  unsigned int seed;

  /* how it's usually called */
  char name[100];

  /* maximum number of slice, the source can be put
    if the correlator is measured in T(Z)-direction this will be set to
    T(LZ) by init_measurements
  */
  int max_source_slice;

  /* for correlators, can also measure all time-slices or average over samples */
  int all_time_slices;
  int no_samples;

  // step size for gradient flow measurement
  double gf_eps;
  // maximum flow time for gf measuremnt
  double gf_tmax;

  /* functions for the measurement */
  void (*measurefunc)(const int traj, const int id, const int ieo);

  ExternalLibrary external_library;

  // measuring the 4x4 matrix of correlators in the 1+1 sector: https://arxiv.org/abs/1005.2042
  int measure_heavy_mesons;        // 1 or 0: heavy mesons measured or not
  int write_heavy_mesons_sources;  // 1 or 0: write the stochastic sources of the heavy mesons
                                   // measurement
  int write_heavy_mesons_props;    // 1 or 0: write the propagators of the heavy mesons measurement

  // Osterwalder-Seiler (OS) strange valence quarks in the correlator measurement (K+-, K0,
  // connected eta_s, s-sbar'), one OS strange quark per operator in os_strange_operators, and OS
  // charm valence quarks (D+-, D0, connected eta_c, c-cbar'), one per operator in
  // os_charm_operators
  int measure_os_mesons;        // 1 or 0: OS mesons measured or not
  int no_os_strange_operators;  // number of entries of os_strange_operators
  int os_strange_operators[max_no_os_strange_operators];  // operator indices (input order)
  int no_os_charm_operators;    // number of entries of os_charm_operators
  int os_charm_operators[max_no_os_charm_operators];  // operator indices (input order)
  int write_os_mesons_sources;  // 1 or 0: write the stochastic source of the OS-meson measurement
  int write_os_mesons_props;    // 1 or 0: write the propagators of the OS-meson measurement

} measurement;

/* list of all monomials */
extern measurement measurement_list[max_no_measurements];
extern int no_measurements;

/* add a new measurement to the list of measurements */
int add_measurement(const enum MEAS_TYPE);
/* initialise all measurements in the list */
int init_measurements();
/* free space again */
void free_measurements();

void dummy_meas(const int traj, const int id, const int ieo);

#endif
