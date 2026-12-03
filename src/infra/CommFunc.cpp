/*
 * Implementations of the commonly-used functions
 *
 * 2010 by Jian Yang <jian.yang.qt@gmail.com>
 *
 * This file is distributed under the GNU General Public
 * License, Version 3.  Please see the file LICENSE for more
 * details
 */

#include "infra/CommFunc.h"

#include "infra/Logger.h"

#include <algorithm>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <sstream>
#include <string>

int CommFunc::rand_seed() {
    std::stringstream str_strm;
    str_strm << time(nullptr);
    std::string seed_str = str_strm.str();
    std::reverse(seed_str.begin(), seed_str.end());
    seed_str.erase(seed_str.begin() + 7, seed_str.end());
    return (abs(atoi(seed_str.c_str())));
}

void CommFunc::FileExist(std::string filename) {
    std::ifstream ifile(filename.c_str());
    if (!ifile) LOGGER.e(0, "cannot open the file [" + filename + "] to read.");
}
