/*
 * Interface to the commonly-used functions
 *
 * 2010 by Jian Yang <jian.yang.qt@gmail.com>
 *
 * This file is distributed under the GNU General Public
 * License, Version 3.  Please see the file LICENSE for more
 * details
 */

#pragma once

#include <string>

namespace CommFunc {
int rand_seed(); // positive value, return random seed using the system time
void FileExist(std::string filename);
} // namespace CommFunc
