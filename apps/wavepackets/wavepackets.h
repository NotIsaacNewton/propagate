// SPDX-License-Identifier: LicenseRef-MITNC-1.1
// Rights-Reserved: TDM reserved under EU 2019/790 Art. 4(3), subject to LICENSE

#ifndef WAVEPACKETS_H
#define WAVEPACKETS_H

#include <functional>
#include "file_tools.h"
#include "fftw3.h"
#include "interpolate_1d.h"

// Gaussian wave-packet
// Gaussian
double gaussian(double x, double delta, double pos);
// gives Gaussian momentum
void gaussianMoving(double x, double delta, double momentum, double pos, fftw_complex out);
// prepares wave-packet
std::function<void(double, fftw_complex)> gaussianWP(double delta, double momentum, double pos);

// SHO ground-state
std::function<void(double, fftw_complex)> shoGround();

// SHO first excited state
std::function<void(double, fftw_complex)> shoExcited();

// test state (for imaginary time propagation)
std::function<void(double, fftw_complex)> test();

// utility function for filling intially-empty channels
std::function<void(double, fftw_complex)> zeroState();

// utility (possibly temporary) struct so potential functions can own their interpolation data
struct interpolationData {
    std::vector<double> grid;
    std::vector<double> ground;
    spline_interp interpolator;

    interpolationData(std::vector<double> x, std::vector<double> y)
        : grid(std::move(x)),
          ground(std::move(y)),
          interpolator(grid, ground) {}
};

// read function from file of raw doubles
std::function<void(double, fftw_complex)> psiFromFile(const inputs& in);

// diagonalizes in potential and returns ground state wavefunction
std::function<void(double, fftw_complex)> diagonalizeState(const inputs& in, double mass);

// map of options
std::function<void(double, fftw_complex)> buildWavepacket(const inputs& in);

#endif //WAVEPACKETS_H
