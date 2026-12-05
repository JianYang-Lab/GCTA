#pragma once

// Parses the legacy (version 1) command line and runs the requested analysis.
// The typed command families live beside it in cli/TypedRunners.h.
void option(int option_num, char* option_str[]);
