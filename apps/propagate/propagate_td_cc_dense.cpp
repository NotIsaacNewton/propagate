// SPDX-License-Identifier: LicenseRef-MITNC-1.1
// Rights-Reserved: TDM reserved under EU 2019/790 Art. 4(3), subject to LICENSE

#include "propagate_td_cc_dense.h"
#include "fftw_complex_tools.h"
#include "console_tools.h"
#include <iostream>
#include <string>
#include <fstream>
#include <chrono>
#include <print>
#include <algorithm>
#include <omp.h>
#include "potentials_td_cc.h"
#include "potentials_td.h"

// applies potential operator using dense hermitian matrix diagonalization ZHEEVR routine from LAPACK
void applyPotentialOperatorDense(const inputs& in, const int tick,
    const std::function<hermitian_matrix(double,double)>& potential, const std::vector<fftw_complex*>& psi,
    const bool save, std::vector<std::vector<double>>& eigenvalues,
    std::vector<std::vector<lapack_complex_double>>& eigenvectors, std::vector<std::vector<lapack_int>>& isuppz) {
    // DEBUG: write transition dipole magnitudes to a file
    std::vector<double> temp(in.continuum_channels);
    for (int c = 0; c < in.continuum_channels; c++) {
        temp[c] = std::abs(potential(in.dx + in.initial_pos, (tick+0.5)*in.dt + in.initial_t)(0,c));
    }
    writeArray1D(in.min_energy, in.dE, in.continuum_channels, "dipole_debug.dat", temp);
    // parallel over the spatial grid
    #pragma omp parallel default(none) shared(in, tick, potential, psi, save, eigenvalues, eigenvectors, isuppz)
    {
        // scratch for intermediate wavefunction
        std::vector<std::complex<double>> psi_vec(in.channels);
        // scratch for coefficients
        std::vector<std::complex<double>> coeff(in.channels);
        #pragma omp for
        for (int i = 0; i < in.space_grid; i++) {
            hermitian_matrix H = potential(i*in.dx + in.initial_pos, (tick+0.5)*in.dt + in.initial_t);
            for (int c1 = 0; c1 < in.channels; c1++) {
                for (int c2 = c1+1; c2 < in.channels; c2++) {
                    H(c1, c2) *= electricField(in.initial_t + (tick + 0.5)*in.dt,
                        in.pot_position_1, in.pot_position_2, in.strength_1, in.strength_2);
                }
            }
            // call ZHEEVR
            save ? diagonalizeHermitianMatrix(H, eigenvalues[i], eigenvectors[i], isuppz[i]) : void();
            // apply e^{-i * eigenvalue * dt/2} in eigenbasis
            // project psi onto eigenvectors
            for (int c = 0; c < in.channels; c++) {
                psi_vec[c] = {psi[c][i][0], psi[c][i][1]};
            }
            // phases for transform
            std::vector<double> phases(in.channels);
            for (int k = 0; k < in.channels; k++) {
                phases[k] = -eigenvalues[i][k] * in.dt / 2.0;
            }
            // apply transformation in eigenbasis
            eigenbasisTransform(in.channels, eigenvectors[i], phases, psi_vec, coeff);
            // write to psi
            for (int c = 0; c < in.channels; c++) {
                psi[c][i][0] = psi_vec[c].real();
                psi[c][i][1] = psi_vec[c].imag();
            }
        }
    }
}

// propagates psi in potential from tick to tick + 1
void propTickDense(const int& tick, const inputs& in, const std::vector<fftw_complex*>& psi,
    const std::function<hermitian_matrix(double,double)>& potential, const fftw_complex* T,
    const std::vector<fftw_plan>& fft, const std::vector<fftw_plan>& ifft, const double scale,
    std::vector<std::vector<double>>& eigenvalues, std::vector<std::vector<lapack_complex_double>>& eigenvectors,
    std::vector<std::vector<lapack_int>>& isuppz) {
    // apply potential operators
    applyPotentialOperatorDense(in, tick, potential, psi, true,
        eigenvalues, eigenvectors, isuppz);
    // execute fft
    fftExecuteCC(in.space_grid, in.channels, psi, fft);
    // apply kinetic energy operator
    applyKineticOperatorCC(in.space_grid, in.channels, psi, T);
    // execute ifft
    ifftExecuteCC(in.space_grid, in.channels, psi, ifft);
    // normalize fftw result (fftw uses non-normalized fft algorithm)
    fftwNormCC(in, scale, psi);
    // apply potential operators
    applyPotentialOperatorDense(in, tick, potential, psi, false,
        eigenvalues, eigenvectors, isuppz);
}

// propagates wavefunction based on general values
void propagateTDCCDense(const inputs& in, const std::string& data) {
    // get initial wavepacket with RAII
    // psip owns the lifetime of psi's data
    auto psip = getWavepacketCC(in, data); // vector of pointers
    std::vector<fftw_complex*> psi(in.channels);
    for (int c = 0; c < in.channels; c++) {
        psi[c] = psip[c].get();
    }
    // prep fftw variables and plans
    fftw_init_threads();
    fftw_plan_with_nthreads(omp_get_max_threads());
    auto [fft_ptrs,
        ifft_ptrs,
        Tp,
        V_d_raw,
        V_c] = fftwPrepTDCC(in, psi, data);
    std::vector<fftw_complex*> V_d(in.channels);
    std::vector<fftw_plan> fft(in.channels), ifft(in.channels);
    for (int c = 0; c < in.channels; c++) {
        V_d[c] = V_d_raw[c].get();
        fft[c] = fft_ptrs[c].get();
        ifft[c] = ifft_ptrs[c].get();
    }
    fftw_complex* T = Tp.get();
    // get potential
    auto potential = buildPotentialTDCC(in);
    // scale for normalizing fft result
    const double scale = 1.0 / in.space_grid;
    // allocate eigenvalue and eigenvector arrays + other LAPACK necessities for diagonalization
    std::vector eigenvalues(in.space_grid, std::vector<double>(in.channels));
    std::vector eigenvectors(in.space_grid, std::vector<lapack_complex_double>(in.channels * in.channels));
    std::vector isuppz(in.space_grid, std::vector<lapack_int>(2 * in.channels));
    // open output file and buffer
    auto [wf, buffer] = openWFOutputFile(in, data);
    // norm psi (often slightly off norm) and check norm
    normalizeCC(in.space_grid, in.dx, in.channels, psi); // normalize psi
    double mag = normCC(in.space_grid, in.dx, in.channels, psi); // recalculate norm
    std::print("The initial norm is {}\n", mag);
    // spacer
    spacer(RESET);
    // console output
    std::cout << "Propagating...\n";
    // propagation loop
    progressBar(GREEN, 0);
    std::cout << std::flush;
    for (int t = 0; t < in.time_grid; t++) {
        // print completion % to console
        if ((t+1) % (in.time_grid / 100) == 0) {
            progressBar(GREEN, 100*(t+1)/in.time_grid);
            std::cout << std::flush;
        }
        // write lines in output buffer
        writeOutputCC(psi, t, in, buffer);
        // propagate for one tick
        propTickDense(t, in, psi, potential, T, fft, ifft, scale,
            eigenvalues, eigenvectors, isuppz);
    }
    // save buffer to output file and close the file
    wf.write(reinterpret_cast<const char*>(buffer.data()),
         static_cast<std::streamsize>(buffer.size() * sizeof(double)));
    wf.close();
    // console output
    std::cout << "\n";
    // spacer
    spacer(RESET);
    // check norm
    mag = normCC(in.space_grid, in.dx, in.channels, psi);
    std::cout << RED << "Check norm:\n" << RESET;
    std::print("The final norm is {}\n", mag);
    // save PEY
    savePEY(psi, in, data);
}
