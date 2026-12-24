// SPDX-License-Identifier: LicenseRef-MITNC-1.1
// Rights-Reserved: TDM reserved under EU 2019/790 Art. 4(3), subject to LICENSE

#ifndef PROPAGATE_WAVEPACKETS_CC_H
#define PROPAGATE_WAVEPACKETS_CC_H

#include <functional>
#include "fftw3.h"
#include "file_tools.h"

// wavepacket builder for CC
std::vector<std::function<void(double, fftw_complex)>> buildWavepacketCC(const inputs& in);

#endif //PROPAGATE_WAVEPACKETS_CC_H
