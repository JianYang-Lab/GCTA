#include "infra/GzipInputStream.h"

#include <ios>
#include <streambuf>

GzipInputStream::GzipInputStream()
    : std::istream(nullptr), file_(), compressed_() {
    this->init(nullptr);
}

GzipInputStream::GzipInputStream(const char* name,
                                 std::ios_base::openmode mode)
    : std::istream(nullptr), file_(), compressed_() {
    this->clear();
    open(name, mode);
}

GzipInputStream::~GzipInputStream() = default;

void GzipInputStream::open(const char* name,
                           std::ios_base::openmode mode) {
    const auto invalid_modes = std::ios_base::out | std::ios_base::trunc | std::ios_base::app;
    if (name == nullptr || is_open() || (mode & invalid_modes) != std::ios_base::openmode(0)) {
        this->setstate(std::ios_base::failbit);
        return;
    }

    if (!file_) file_ = std::make_unique<std::ifstream>();
    file_->clear();
    file_->open(name, mode | std::ios_base::in | std::ios_base::binary);
    if (!file_->is_open()) {
        this->setstate(std::ios_base::failbit);
        return;
    }

    char magic[2] = {};
    file_->read(magic, 2);
    const bool is_gzip = file_->gcount() == 2 &&
                         static_cast<unsigned char>(magic[0]) == 0x1f &&
                         static_cast<unsigned char>(magic[1]) == 0x8b;
    file_->clear();
    file_->seekg(0, std::ios_base::beg);
    if (file_->fail()) {
        file_->close();
        this->setstate(std::ios_base::failbit);
        return;
    }

    std::streambuf* buffer = file_->rdbuf();
    if (is_gzip) {
        // GCTA accepts gzip and plain files, but does not infer zlib streams
        // from two bytes that can also occur in ordinary text.
        compressed_ = std::make_unique<zstr::istreambuf>(
            file_->rdbuf(), zstr::default_buff_size, true, 31);
        buffer = compressed_.get();
    }
    this->set_rdbuf(buffer);
    this->clear();
}

bool GzipInputStream::is_open() const {
    return file_ && file_->is_open();
}

void GzipInputStream::close() {
    if (!is_open()) {
        this->setstate(std::ios_base::failbit);
        return;
    }
    this->set_rdbuf(nullptr);
    compressed_.reset();
    file_->close();
    if (file_->fail()) this->setstate(std::ios_base::failbit);
}
