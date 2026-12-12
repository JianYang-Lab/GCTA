#include "infra/GzipOutputStream.h"

#include <cstdio>
#include <exception>
#include <ios>
#include <streambuf>

GzipOutputStream::GzipOutputStream()
    : std::ostream(nullptr), file_(), compressed_() {
    this->init(nullptr);
}

GzipOutputStream::GzipOutputStream(const char* name,
                                   std::ios_base::openmode mode)
    : std::ostream(nullptr), file_(), compressed_() {
    this->clear();
    open(name, mode);
}

GzipOutputStream::~GzipOutputStream() {
    if (is_open()) close();
}

void GzipOutputStream::open(const char* name,
                            std::ios_base::openmode mode) {
    const bool invalid_mode = (mode & std::ios_base::in) != std::ios_base::openmode(0) ||
                              ((mode & std::ios_base::app) != std::ios_base::openmode(0) &&
                               (mode & std::ios_base::trunc) != std::ios_base::openmode(0));
    if (name == nullptr || is_open() || invalid_mode) {
        this->setstate(std::ios_base::failbit);
        return;
    }

    if (!file_) file_ = std::make_unique<std::ofstream>();
    file_->clear();
    file_->open(name, mode | std::ios_base::out | std::ios_base::binary);
    if (!file_->is_open()) {
        this->setstate(std::ios_base::failbit);
        return;
    }

    // macOS defines BUFSIZ as 1024 whereas Linux glibc uses 8192. Using a fixed
    // 8192-byte buffer matches Linux's deflate chunking identically while
    // eliminating 8x excess write/deflate calls on macOS.
    constexpr std::size_t GZIP_BUFFER_SIZE = 8192;
    compressed_ = std::make_unique<zstr::ostreambuf>(
        file_->rdbuf(), GZIP_BUFFER_SIZE, Z_DEFAULT_COMPRESSION, 31);
    this->set_rdbuf(compressed_.get());
    this->clear();
}

bool GzipOutputStream::is_open() const {
    return file_ && file_->is_open();
}

void GzipOutputStream::close() {
    if (!is_open()) {
        this->setstate(std::ios_base::failbit);
        return;
    }

    bool failed = false;
    if (compressed_) {
        try {
            failed = compressed_->pubsync() != 0;
        } catch (const std::exception&) {
            failed = true;
        }
    }
    file_->flush();
    if (file_->fail()) failed = true;
    file_->close();
    if (file_->fail()) failed = true;

    this->set_rdbuf(nullptr);
    compressed_.reset();
    if (failed) this->setstate(std::ios_base::failbit);
}
