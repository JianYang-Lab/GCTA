#pragma once

#include <zstr.hpp>

#include <fstream>
#include <ios>
#include <memory>
#include <ostream>

// Use '\n' for record endings: std::endl finishes a gzip member in zstr.
class GzipOutputStream : public std::ostream {
  public:
    GzipOutputStream();
    explicit GzipOutputStream(const char* name,
                              std::ios_base::openmode mode = std::ios_base::out);
    ~GzipOutputStream() override;

    void open(const char* name,
              std::ios_base::openmode mode = std::ios_base::out);
    bool is_open() const;
    void close();

  private:
    std::unique_ptr<std::ofstream> file_;
    std::unique_ptr<zstr::ostreambuf> compressed_;
};
