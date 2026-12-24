// SPDX-License-Identifier: LicenseRef-MITNC-1.1
// Rights-Reserved: TDM reserved under EU 2019/790 Art. 4(3), subject to LICENSE

#include "potentials_td.h"
#include "potentials.h"
#include <cmath>
#include <string>
#include <memory>

// well + wave
std::function<double(double, double)> electricBarrier(double start_pos, double end_pos,
    double strength_1, double strength_2) {
    return [start_pos, end_pos, strength_1, strength_2](const double x, const double t) {
        return x <= end_pos && x >= start_pos ?
        strength_1 + std::abs(strength_1)*cos(strength_2*x-137*strength_2*t)*exp(-(x-t+8)*(x-t+8)/8) :
        std::abs(strength_1)*cos(strength_2*x-137*strength_2*t)*exp(-(x-t+8)*(x-t+8)/8);
    };
}

// harmonic oscillator + wave
std::function<double(double, double)> electricSho(const double strength, const double k) {
    return [strength, k](const double x, const double t) {
        return strength*x*x/2 + std::abs(strength)*50*cos(k*x-137*k*t)*exp(-(x-t+4)*(x-t+4)/1);
    };
}

// time-dependent gaussian
double gaussian(const double t, const double delta, const double pos) {
    return exp(-(t-pos)*(t-pos)/(2*(delta*delta)));
}
// electric field
double electricField(const double t, const double delta, const double pos,
    const double intensity, const double omega) {
    return intensity*gaussian(t, delta, pos)*cos(omega*(t-pos));
}
std::function<double(double, double)> electricHydrogen(const double delta, const double pos,
    const double intensity, const double omega) {
    return [delta, pos, intensity, omega](const double x, const double t) {
        return -1/std::sqrt(1 + x*x) + x*electricField(t, delta, pos, intensity, omega);
    };
}

// potential builder + map of options
std::function<double(double, double)> buildPotentialTD(const inputs& in) {
    std::unordered_map<std::string, std::function<std::function<double(double, double)>()>> const potentials = {
        {"electricwell",    [in] {
            return electricBarrier(in.pot_position_1,in.pot_position_2,
                in.strength_1, in.strength_2);
            }},
        {"electricsho",     [in] {
            return electricSho(in.strength_1,in.strength_2);
            }},
        {"electrichydrogen",[in] {
            return electricHydrogen(in.pot_position_1, in.pot_position_2,
                in.strength_1, in.strength_2);
            }},
        {"file",            [in] {
            auto pot = std::make_shared<potential_from_file>(in);
            return [pot, in](const double x, const double t) {
                return pot->interpolator.interp_threaded(x) + x*electricField(t,
                    in.pot_position_1, in.pot_position_2, in.strength_1, in.strength_2);
            };
            }}
    };
    return potentials.at(in.potential_type)();
}
