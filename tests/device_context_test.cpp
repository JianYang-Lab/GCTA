#include "cli/CliRuntime.h"

#include "infra/Logger.h"
#include "infra/system_info.h"

#include "linalg/ExecutionContext.hpp"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <string>

namespace {

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

} // namespace

int main(int argc, char** argv) {
    if (cli::compute_device_description("cpu", 0, "Apple M2 Pro") != "Compute device: cpu (Apple M2 Pro)" ||
        cli::compute_device_description("cuda", 1, "NVIDIA GeForce RTX 4090") !=
            "Compute device: cuda (gpu-id 1: NVIDIA GeForce RTX 4090)" ||
        cli::compute_device_description("metal", 0, "Apple M2 Pro") !=
            "Compute device: metal (gpu-id 0: Apple M2 Pro)") {
        return fail("compute_device_description format mismatch");
    }

    const std::filesystem::path log_path = std::filesystem::temp_directory_path() / "gcta_device_context_test.log";
    std::filesystem::remove(log_path);
    LOGGER.open(log_path.string());

    const gcta_linalg::ExecutionContext cpu_context = cli::device_execution_context("cpu", 0);
    if (cpu_context.backend != gcta_linalg::BackendKind::Cpu) {
        return fail("device_execution_context did not return the CPU backend");
    }

    bool cuda_threw = false;
    if (argc > 1 && std::string(argv[1]) == "--cuda-stub") {
        try {
            (void)cli::device_execution_context("cuda", 0);
        } catch (const std::runtime_error&) {
            cuda_threw = true;
        }
        if (!cuda_threw) {
            LOGGER.close();
            return fail("device_execution_context(cuda) did not throw on a CUDA stub build");
        }
    }

    LOGGER.close();
    std::ifstream stream(log_path);
    const std::string contents((std::istreambuf_iterator<char>(stream)), std::istreambuf_iterator<char>());
    std::filesystem::remove(log_path);

    const std::string expected_cpu_line = "Compute device: cpu (" + get_cpu_name() + ")";
    std::size_t cpu_lines = 0;
    std::size_t device_lines = 0;
    std::size_t position = 0;
    while (position <= contents.size()) {
        const std::size_t end = contents.find('\n', position);
        const std::string line = contents.substr(position, end == std::string::npos ? std::string::npos : end - position);
        if (line.rfind("Compute device:", 0) == 0) {
            ++device_lines;
            if (line == expected_cpu_line) ++cpu_lines;
        }
        if (end == std::string::npos) break;
        position = end + 1;
    }
    if (cpu_lines != 1 || device_lines != 1) {
        return fail("log did not contain exactly one matching Compute device: line");
    }
    return 0;
}
