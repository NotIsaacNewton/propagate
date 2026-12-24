// SPDX-License-Identifier: LicenseRef-MITNC-1.1
// Rights-Reserved: TDM reserved under EU 2019/790 Art. 4(3), subject to LICENSE

#ifndef PROPAGATE_POTENTIALS_TD_H
#define PROPAGATE_POTENTIALS_TD_H

#include <functional>
#include "file_tools.h"

// well + wave
std::function<double(double, double)> electricBarrier(double start_pos, double end_pos,
    double strength_1, double strength_2);
// harmonic oscillator + wave
std::function<double(double, double)> electricSho(double strength, double k);
// time-dependent Gaussian
double gaussian(double t, double delta, double pos);
// electric field
double electricField(double t, double delta, double pos, double intensity, double omega);
// dipole-coupled soft-core hydrogen
std::function<double(double, double)> electricHydrogen(double delta, double pos, double intensity, double omega);

// potential builder + map of options
std::function<double(double, double)> buildPotentialTD(const inputs& in);

#endif //PROPAGATE_POTENTIALS_TD_H
