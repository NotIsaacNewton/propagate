// SPDX-License-Identifier: LicenseRef-MITNC-1.1
// Rights-Reserved: TDM reserved under EU 2019/790 Art. 4(3), subject to LICENSE

#ifndef CONSOLE_TOOLS_H
#define CONSOLE_TOOLS_H

#include <string>

// ANSI escape codes for colors
#define RESET   "\033[0m"
#define RED     "\033[31m"
#define GREEN   "\033[32m"
#define YELLOW  "\033[33m"
#define BLUE    "\033[34m"
#define MAGENTA "\033[35m"
#define CYAN    "\033[36m"
#define GRAY    "\033[90m"

// spacer
void spacer(const std::string& color);
// thick spacer
void spacerThick(const std::string& color);
// chunky spacer
void spacerChunky(const std::string& color);
// fancy spacer
void spacerFancy(const std::string& color);
// chain spacer
void spacerChain(const std::string& color);
// progress bar builder
std::string makeBar(int progress);
// simple progress bar
void progressBar(const std::string& color, int progress);
// reset
void reset();

#endif //CONSOLE_TOOLS_H
