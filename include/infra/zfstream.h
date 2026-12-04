/*
 * A C++ I/O streams interface to the zlib gz* functions
 *
 * by Ludwig Schwardt <schwardt@sun.ac.za>
 * original version by Kevin Ruland <kevin@rodin.wustl.edu>
 *
 * This version is standard-compliant and compatible with gcc 3.x.
 */

#pragma once

#include "zlib.h"

#include <cstddef>
#include <cstdio>
#include <ios>
#include <istream> // not iostream, since we don't need cin/cout
#include <ostream>
#include <streambuf>

/*****************************************************************************/

/**
 *  @brief  Gzipped file stream buffer class.
 *
 *  This class implements basic_filebuf for gzipped files. It doesn't yet support
 *  seeking (allowed by zlib but slow/limited), putback and read/write access
 *  (tricky). Otherwise, it attempts to be a drop-in replacement for the standard
 *  file streambuf.
 */
class gzfilebuf : public std::streambuf {
  public:
    //  Default constructor.
    gzfilebuf();

    //  Destructor.
    ~gzfilebuf() override;

    /**
     *  @brief  Set compression level and strategy on the fly.
     *  @param  comp_level  Compression level (see zlib.h for allowed values)
     *  @param  comp_strategy  Compression strategy (see zlib.h for allowed values)
     *  @return  Z_OK on success, Z_STREAM_ERROR otherwise.
     *
     *  Unfortunately, these parameters cannot be modified separately, as the
     *  previous zfstream version assumed. Since the strategy is seldom changed,
     *  it can default and setcompression(level) then becomes like the old
     *  setcompressionlevel(level).
     */
    int
    setcompression(int comp_level,
                   int comp_strategy = Z_DEFAULT_STRATEGY);

    /**
     *  @brief  Check if file is open.
     *  @return  True if file is open.
     */
    bool
    is_open() const {
        return (file_ != nullptr);
    }

    /**
     *  @brief  Open gzipped file.
     *  @param  name  File name.
     *  @param  mode  Open mode flags.
     *  @return  @c this on success, NULL on failure.
     */
    gzfilebuf*
    open(const char* name,
         std::ios_base::openmode mode);

    /**
     *  @brief  Attach to already open gzipped file.
     *  @param  fd  File descriptor.
     *  @param  mode  Open mode flags.
     *  @return  @c this on success, NULL on failure.
     */
    gzfilebuf*
    attach(int fd,
           std::ios_base::openmode mode);

    /**
     *  @brief  Close gzipped file.
     *  @return  @c this on success, NULL on failure.
     */
    gzfilebuf*
    close();

  protected:
    /**
     *  @brief  Convert ios open mode int to mode string used by zlib.
     *  @return  True if valid mode flag combination.
     */
    bool
    open_mode(std::ios_base::openmode mode,
              char* c_mode) const;

    /**
     *  @brief  Number of characters available in stream buffer.
     *  @return  Number of characters.
     *
     *  This indicates number of characters in get area of stream buffer.
     *  These characters can be read without accessing the gzipped file.
     */
    std::streamsize
    showmanyc() override;

    /**
     *  @brief  Fill get area from gzipped file.
     *  @return  First character in get area on success, EOF on error.
     *
     *  This actually reads characters from gzipped file to stream
     *  buffer. Always buffered.
     */
    int_type
    underflow() override;

    /**
     *  @brief  Write put area to gzipped file.
     *  @param  extra_char  Extra character to add to buffer contents.
     *  @return  Non-EOF on success, EOF on error.
     *
     *  This actually writes characters in stream buffer to
     *  gzipped file. With unbuffered output this is done one
     *  character at a time.
     */
    int_type
    overflow(int_type extra_char = traits_type::eof()) override;

    /**
     *  @brief  Installs external stream buffer.
     *  @param  external_buffer  Pointer to char buffer.
     *  @param  external_buffer_size  Size of external buffer.
     *  @return  @c this on success, NULL on failure.
     *
     *  Call setbuf(0,0) to enable unbuffered output.
     */
    std::streambuf*
    setbuf(char_type* external_buffer,
           std::streamsize external_buffer_size) override;

    /**
     *  @brief  Flush stream buffer to file.
     *  @return  0 on success, -1 on error.
     *
     *  This calls underflow(EOF) to do the job.
     */
    int
    sync() override;

    //
    // Some future enhancements
    //
    //  virtual int_type uflow();
    //  virtual int_type pbackfail(int_type c = traits_type::eof());
    //  virtual pos_type
    //  seekoff(off_type off,
    //          std::ios_base::seekdir way,
    //          std::ios_base::openmode mode = std::ios_base::in|std::ios_base::out);
    //  virtual pos_type
    //  seekpos(pos_type sp,
    //          std::ios_base::openmode mode = std::ios_base::in|std::ios_base::out);

  private:
    /**
     *  @brief  Allocate internal buffer.
     *
     *  This function is safe to call multiple times. It will ensure
     *  that a proper internal buffer exists if it is required. If the
     *  buffer already exists or is external, the buffer pointers will be
     *  reset to their original state.
     */
    void
    enable_buffer();

    /**
     *  @brief  Destroy internal buffer.
     *
     *  This function is safe to call multiple times. It will ensure
     *  that the internal buffer is deallocated if it exists. In any
     *  case, it will also reset the buffer pointers.
     */
    void
    disable_buffer();

    /**
     *  Underlying file pointer.
     */
    gzFile file_ = nullptr;

    /**
     *  Mode in which file was opened.
     */
    std::ios_base::openmode io_mode_ = std::ios_base::openmode(0);

    /**
     *  @brief  True if this object owns file descriptor.
     *
     *  This makes the class responsible for closing the file
     *  upon destruction.
     */
    bool own_fd_ = false;

    /**
     *  @brief  Stream buffer.
     *
     *  For simplicity this remains allocated on the free store for the
     *  entire life span of the gzfilebuf object, unless replaced by setbuf.
     */
    char_type* buffer_ = nullptr;

    /**
     *  @brief  Stream buffer size.
     *
     *  Defaults to system default buffer size (typically 8192 bytes).
     *  Modified by setbuf.
     */
    std::streamsize buffer_size_ = BUFSIZ;

    /**
     *  @brief  True if this object owns stream buffer.
     *
     *  This makes the class responsible for deleting the buffer
     *  upon destruction.
     */
    bool own_buffer_ = true;
};

/*****************************************************************************/

/**
 *  @brief  Gzipped file input stream class.
 *
 *  This class implements ifstream for gzipped files. Seeking and putback
 *  is not supported yet.
 */
class gzifstream : public std::istream {
  public:
    //  Default constructor
    gzifstream();

    /**
     *  @brief  Construct stream on gzipped file to be opened.
     *  @param  name  File name.
     *  @param  mode  Open mode flags (forced to contain ios::in).
     */
    explicit gzifstream(const char* name,
                        std::ios_base::openmode mode = std::ios_base::in);

    /**
     *  @brief  Construct stream on already open gzipped file.
     *  @param  fd    File descriptor.
     *  @param  mode  Open mode flags (forced to contain ios::in).
     */
    explicit gzifstream(int fd,
                        std::ios_base::openmode mode = std::ios_base::in);

    /**
     *  Obtain underlying stream buffer.
     */
    gzfilebuf*
    rdbuf() const {
        return const_cast<gzfilebuf*>(&sb_);
    }

    /**
     *  @brief  Check if file is open.
     *  @return  True if file is open.
     */
    bool
    is_open() {
        return sb_.is_open();
    }

    /**
     *  @brief  Open gzipped file.
     *  @param  name  File name.
     *  @param  mode  Open mode flags (forced to contain ios::in).
     *
     *  Stream will be in state good() if file opens successfully;
     *  otherwise in state fail(). This differs from the behavior of
     *  ifstream, which never sets the state to good() and therefore
     *  won't allow you to reuse the stream for a second file unless
     *  you manually clear() the state. The choice is a matter of
     *  convenience.
     */
    void
    open(const char* name,
         std::ios_base::openmode mode = std::ios_base::in);

    /**
     *  @brief  Attach to already open gzipped file.
     *  @param  fd  File descriptor.
     *  @param  mode  Open mode flags (forced to contain ios::in).
     *
     *  Stream will be in state good() if attach succeeded; otherwise
     *  in state fail().
     */
    void
    attach(int fd,
           std::ios_base::openmode mode = std::ios_base::in);

    /**
     *  @brief  Close gzipped file.
     *
     *  Stream will be in state fail() if close failed.
     */
    void
    close();

  private:
    /**
     *  Underlying stream buffer.
     */
    gzfilebuf sb_;
};

/*****************************************************************************/

/**
 *  @brief  Gzipped file output stream class.
 *
 *  This class implements ofstream for gzipped files. Seeking and putback
 *  is not supported yet.
 */
class gzofstream : public std::ostream {
  public:
    //  Default constructor
    gzofstream();

    /**
     *  @brief  Construct stream on gzipped file to be opened.
     *  @param  name  File name.
     *  @param  mode  Open mode flags (forced to contain ios::out).
     */
    explicit gzofstream(const char* name,
                        std::ios_base::openmode mode = std::ios_base::out);

    /**
     *  @brief  Construct stream on already open gzipped file.
     *  @param  fd    File descriptor.
     *  @param  mode  Open mode flags (forced to contain ios::out).
     */
    explicit gzofstream(int fd,
                        std::ios_base::openmode mode = std::ios_base::out);

    /**
     *  Obtain underlying stream buffer.
     */
    gzfilebuf*
    rdbuf() const {
        return const_cast<gzfilebuf*>(&sb_);
    }

    /**
     *  @brief  Check if file is open.
     *  @return  True if file is open.
     */
    bool
    is_open() {
        return sb_.is_open();
    }

    /**
     *  @brief  Open gzipped file.
     *  @param  name  File name.
     *  @param  mode  Open mode flags (forced to contain ios::out).
     *
     *  Stream will be in state good() if file opens successfully;
     *  otherwise in state fail(). This differs from the behavior of
     *  ofstream, which never sets the state to good() and therefore
     *  won't allow you to reuse the stream for a second file unless
     *  you manually clear() the state. The choice is a matter of
     *  convenience.
     */
    void
    open(const char* name,
         std::ios_base::openmode mode = std::ios_base::out);

    /**
     *  @brief  Attach to already open gzipped file.
     *  @param  fd  File descriptor.
     *  @param  mode  Open mode flags (forced to contain ios::out).
     *
     *  Stream will be in state good() if attach succeeded; otherwise
     *  in state fail().
     */
    void
    attach(int fd,
           std::ios_base::openmode mode = std::ios_base::out);

    /**
     *  @brief  Close gzipped file.
     *
     *  Stream will be in state fail() if close failed.
     */
    void
    close();

  private:
    /**
     *  Underlying stream buffer.
     */
    gzfilebuf sb_;
};

/*****************************************************************************/

/**
 *  @brief  Gzipped file output stream manipulator class.
 *
 *  This class defines a two-argument manipulator for gzofstream. It is used
 *  as base for the setcompression(int,int) manipulator.
 */
template <typename T1, typename T2>
class gzomanip2 {
  public:
    // Allows insertor to peek at internals
    template <typename Ta, typename Tb>
    friend gzofstream&
    operator<<(gzofstream&,
               const gzomanip2<Ta, Tb>&);

    // Constructor
    gzomanip2(gzofstream& (*manipulator)(gzofstream&, T1, T2),
              T1 v1,
              T2 v2);

  private:
    // Underlying manipulator function
    gzofstream& (*func_)(gzofstream&, T1, T2);

    // Arguments for manipulator function
    T1 val1_;
    T2 val2_;
};

/*****************************************************************************/

// Manipulator function thunks through to stream buffer
inline gzofstream&
setcompression(gzofstream& gzs, int level, int strategy = Z_DEFAULT_STRATEGY) {
    (gzs.rdbuf())->setcompression(level, strategy);
    return gzs;
}

// Manipulator constructor stores arguments
template <typename T1, typename T2>
inline gzomanip2<T1, T2>::gzomanip2(gzofstream& (*manipulator)(gzofstream&, T1, T2),
                                    T1 v1,
                                    T2 v2)
    : func_(manipulator), val1_(v1), val2_(v2) {
}

// Insertor applies underlying manipulator function to stream
template <typename T1, typename T2>
inline gzofstream&
operator<<(gzofstream& stream, const gzomanip2<T1, T2>& manipulator) {
    return (*manipulator.func_)(stream, manipulator.val1_, manipulator.val2_);
}

// Insert this onto stream to simplify setting of compression level
inline gzomanip2<int, int>
setcompression(int level, int strategy = Z_DEFAULT_STRATEGY) {
    return gzomanip2<int, int>(&setcompression, level, strategy);
}
