// SPDX-License-Identifier: LicenseRef-MITNC-1.1
// Rights-Reserved: TDM reserved under EU 2019/790 Art. 4(3), subject to LICENSE

#ifndef PROPAGATE_PROPOGATE_TD_H
#define PROPAGATE_PROPOGATE_TD_H

#include "propagate.h"

// gets potential and returns arrays
std::vector<std::vector<double>> getPotential(const inputs& in, const std::string& data);

// creates potential operator array from data and outputs to op
void definePotentialOperatorTD(const inputs& in, const int& tick, fftw_complex *op,
    const std::function<double(double,double)>& potential);

// mask function for edge absorption
double maskFunction(double x);
// applies mask function
void applyMaskFunction(const inputs& in, fftw_complex* psi);

// prepares fftw variables with RAII
fftwResources fftwPrepTD(const inputs& in, fftw_complex *psi, const std::string& data);

// propagates psi in potential from tick to tick + 1
void propTickTD(const int& tick, const inputs& in, fftw_complex *psi,
    const std::function<double(double,double)>& potential, fftw_complex* V, const fftw_complex* T,
    const fftw_plan* fft, const fftw_plan* ifft, double scale);

// sets up and propagates psi in a TD potential based on general values
void propagateTD(const inputs& in, const std::string& data);

#endif //PROPAGATE_PROPOGATE_TD_H
