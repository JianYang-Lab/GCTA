#include "data/individual/RelationshipIO.h"

#include <Eigen/Dense>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>

#ifndef _WIN32
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

int main() {
    const auto directory = std::filesystem::temp_directory_path() /
                           ("gcta_relationship_io_" +
                            std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(directory);
    const std::string prefix = (directory / "grm").string();
    Eigen::MatrixXd matrix(2, 2);
    matrix << 1.0, 0.5,
        0.5, 2.0;
    Eigen::MatrixXd denominators = Eigen::MatrixXd::Constant(2, 2, 3.0);
    relationship_io::write(prefix, {"F1", "F2"}, {"I1", "I2"}, matrix, denominators, true);
    std::ifstream ids(prefix + ".grm.id");
    std::string family;
    std::string individual;
    if (!(ids >> family >> individual) || family != "F1" || individual != "I1") {
        std::filesystem::remove_all(directory);
        return fail("relationship ID file differs");
    }
    // Binary output stores the lower triangle of both the matrix and the
    // denominator counts as one float per pair.
    if (std::filesystem::file_size(prefix + ".grm.bin") != 3 * sizeof(float) ||
        std::filesystem::file_size(prefix + ".grm.N.bin") != 3 * sizeof(float)) {
        std::filesystem::remove_all(directory);
        return fail("relationship binary file size differs");
    }
    std::filesystem::remove_all(directory);

#ifndef _WIN32
    // Family IDs, individual IDs and matrix rows must agree; the mismatch is
    // reported through LOGGER.e, which exits, so it runs in a child process.
    const pid_t child = fork();
    if (child < 0) return fail("could not fork the inconsistent-size case");
    if (child == 0) {
        relationship_io::write(prefix, {"F1"}, {"I1"}, Eigen::MatrixXd::Zero(2, 2),
                               Eigen::MatrixXd::Zero(2, 2), true);
        _exit(0);
    }
    int status = 0;
    if (waitpid(child, &status, 0) != child || !WIFEXITED(status) || WEXITSTATUS(status) == 0) {
        return fail("inconsistent relationship matrix sizes were accepted");
    }
#endif
    return 0;
}
