// SPDX-License-Identifier: LicenseRef-MITNC-1.1
// Rights-Reserved: TDM reserved under EU 2019/790 Art. 4(3), subject to LICENSE

#include <functional>
#include <numbers>
#include <string>
#include <cmath>
#include <map>
#include <unordered_map>
#include <memory>
#include <print>
#include "wavepackets.h"
#include "file_tools.h"
#include "interpolate_1d.h"
#include "potentials_td_cc.h"

double gaussian(const double x, const double delta, const double pos) {
    return pow(1/(std::numbers::pi * (delta*delta)), 1.0/4.0)*exp(-(x-pos)*(x-pos)/(2*(delta*delta)));
}

// gives Gaussian momentum
void gaussianMoving(const double x, const double delta, const double momentum, const double pos,
    fftw_complex out) {
    const double re = cos(momentum * x);
    const double im = sin(momentum * x);
    out[0] = re*gaussian(x, delta, pos);
    out[1] = im*gaussian(x, delta, pos);
}

// prepares wave-packet
std::function<void(double, fftw_complex)> gaussianWP(const double delta, const double momentum,
    const double pos) {
    return [delta, momentum, pos](const double x, fftw_complex out) {
        gaussianMoving(x, delta, momentum, pos, out);
    };
}

// SHO ground-state
std::function<void(double, fftw_complex)> shoGround() {
    return [](const double x, fftw_complex out) {
        const double psi = pow(1/std::numbers::pi, 1.0/4.0)*exp(-x*x/2);
        out[0] = psi;
        out[1] = 0;
    };
}

// SHO first excited state
std::function<void(double, fftw_complex)> shoExcited() {
    return [](const double x, fftw_complex out) {
        const double psi = pow(1/std::numbers::pi, 1.0/4.0)*sqrt(2)*x*exp(-x*x/2);
        out[0] = psi;
        out[1] = 0;
    };
}

// test state (for imaginary time propagation)
std::function<void(double, fftw_complex)> test() {
    return [](const double x, fftw_complex out) {
        double psi;
        x <= 4 && x >= -4 ? psi = -x*x : psi = 0;
        out[0] = psi;
        out[1] = 0;
    };
}

// utility function for filling intially-empty channels
std::function<void(double, fftw_complex)> zeroState() {
    return [](const double, fftw_complex out) {
        out[0] = 0.0;
        out[1] = 0.0;
    };
}

// read function from file of raw doubles
std::function<void(double, fftw_complex)> psiFromFile(const inputs& in) {
    std::vector<double> temp(in.space_grid_coarse); // stores temp wavefunction for interpolation
    readArray1D(in.input_psi_file, temp); // reads from file
    std::vector<double> grid(in.space_grid_coarse); // stores coarse grid on which wavefunction is defined
    const double dx = (in.final_pos-in.initial_pos)/(in.space_grid_coarse-1); // width of coarse grid
    // write grid
    #pragma omp parallel for default(none) shared(in, grid, dx)
    for (int i = 0; i < in.space_grid_coarse; i++) {
        grid[i] = in.initial_pos + i*dx;
    }
    spline_interp interpolator(grid, temp); // spline interpolation object
    return [interpolator](const double x, fftw_complex out) {
        out[0] = interpolator.interp_threaded(x);
        out[1] = 0.0;
    };
}

// diagonalizes in potential and returns ground state wavefunction
std::function<void(double, fftw_complex)> diagonalizeState(const inputs& in, const double mass) {
    // get potential
    const auto potential = buildPotentialTDCC(in);
    // prep momentum grid
    const double dk = 2.0*std::numbers::pi / (in.space_grid*in.dx);
    std::vector<double> k(in.space_grid);
    for (int n = 0; n < in.space_grid; n++) {
        const int m = n <= in.space_grid/2 ? n : n-in.space_grid;
        k[n] = m*dk;
    }
    // prep hamiltonian
    hermitian_matrix H(in.space_grid);
    for (int i = 0; i < in.space_grid; i++) {
        for (int j = i; j < in.space_grid; j++) {
            double T = 0.0;
            for (int n = 0; n < in.space_grid; n++) {
                T += k[n]*k[n]*std::cos(2.0*std::numbers::pi*n*(i-j) / in.space_grid);
            }
            T /= 2.0*mass*in.space_grid;
            if (i == j) {
                T += potential(in.initial_pos + i*in.dx, 0.0)(0, 0).real();
                H.d_herm(i) = T;
            } else {
                H.c_herm(i, j) = T;
            }
        }
    }
    // NOTE: temporary for debugging
    for (int j = 0; j < H.N; ++j) {
        for (int i = 0; i <= j; ++i) {
            if (const auto z = H(i, j); !std::isfinite(z.real()) || !std::isfinite(z.imag())) {
                std::print("Invalid H({}, {}) = ({}, {})\n", i, j, z.real(), z.imag());
                }
        }
    }
    // prep diagonalization variables
    std::vector<double> eigenvalues(in.space_grid);
    std::vector<lapack_complex_double> eigenvectors(in.space_grid*in.space_grid);
    std::vector<lapack_int> isuppz(2*in.space_grid);
    diagonalizeHermitianMatrix(H, eigenvalues, eigenvectors, isuppz);
    // grab ground state
    std::vector<double> ground(in.space_grid);
    for (int i = 0; i < in.space_grid; i++) {
        ground[i] = eigenvectors[i].real();
    }
    // write grid
    std::vector<double> grid(in.space_grid);
    #pragma omp parallel for default(none) shared(in, grid)
    for (int i = 0; i < in.space_grid; i++) {
        grid[i] = in.initial_pos + i*in.dx;
    }
    // spline interpolation object and its data
    auto data = std::make_shared<interpolationData>(std::move(grid), std::move(ground));
    // output
    return [data](const double x, fftw_complex out) {
        out[0] = data->interpolator.interp_threaded(x);
        out[1] = 0.0;
    };
}

// map of options
std::function<void(double, fftw_complex)> buildWavepacket(const inputs& in) {
    const std::unordered_map<std::string, std::function<std::function<void(double, fftw_complex)>()>> wavepackets = {
        {"gaussian",    [in] {
            return gaussianWP(in.delta,in.momentum, in.wp_position);
            }},
        {"shoground",   [] { return shoGround(); }},
        {"shoexcited",  [] { return shoExcited(); }},
        {"test",        [] { return test(); }},
        {"file",      [in] { return psiFromFile(in); }},
        {"ground",    [in] { return diagonalizeState(in, 918.576); }},
    };
    return wavepackets.at(in.wavepacket_type)();
}
