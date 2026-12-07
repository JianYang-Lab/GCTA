#pragma once

#include <zstr.hpp>

#include <fstream>
#include <ios>
#include <istream>
#include <memory>

class GzipInputStream : public std::istream {
  public:
    GzipInputStream();
    explicit GzipInputStream(const char* name,
                             std::ios_base::openmode mode = std::ios_base::in);
    ~GzipInputStream() override;

    void open(const char* name,
              std::ios_base::openmode mode = std::ios_base::in);
    bool is_open() const;
    void close();

  private:
    std::unique_ptr<std::ifstream> file_;
    std::unique_ptr<zstr::istreambuf> compressed_;
};
