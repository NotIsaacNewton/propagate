// SPDX-License-Identifier: LicenseRef-MITNC-1.1
// Rights-Reserved: TDM reserved under EU 2019/790 Art. 4(3), subject to LICENSE

#include "wavepackets_cc.h"
#include "wavepackets.h"

// wavepacket builder for CC
std::vector<std::function<void(double, fftw_complex)>> buildWavepacketCC(const inputs& in) {
    std::vector<std::function<void(double, fftw_complex)>> wavepacket(in.channels);
    wavepacket[0] = buildWavepacket(in);
    for (int c = 1; c < in.channels; c++) {
        wavepacket[c] = zeroState();
    }
    return wavepacket;
}
