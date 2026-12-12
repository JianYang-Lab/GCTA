/*
   Asynchronous tri-buffer for parallel loading and processing.

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/
#pragma once

#include "infra/aligned_memory.h"

#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <mutex>
#include <tuple>

struct BufferStat {
    uint8_t write_count_[3] = {0, 0, 0};
    uint8_t read_count_[3] = {0, 0, 0};
    uint8_t next_buffer_read_ = 0;
    uint8_t next_buffer_write_ = 0;
    bool eof_[3] = {false, false, false};
    bool accessed_[3] = {true, true, true};
};

template <typename T>
class AsyncBuffer {
  public:
    AsyncBuffer(uint64_t buffer_size) {
        // A zero-size request is refused like an oversized one: the aligned
        // allocation may answer it with null, and the reader would then write
        // through a buffer that holds nothing.
        if (buffer_size == 0 || buffer_size > std::numeric_limits<std::size_t>::max() / sizeof(T)) return;
        const std::size_t buffer_raw_size = static_cast<std::size_t>(buffer_size) * sizeof(T);
        const std::size_t alignment = infra::cache_line_size();
        int ret1 = infra::aligned_alloc((void**)&(buffer_[0]), alignment, buffer_raw_size);
        int ret2 = infra::aligned_alloc((void**)&(buffer_[1]), alignment, buffer_raw_size);
        int ret3 = infra::aligned_alloc((void**)&(buffer_[2]), alignment, buffer_raw_size);
        if (ret1 != 0 || ret2 != 0 || ret3 != 0) {
            init_status_ = false;
        } else {
            init_status_ = true;
        }
    }

    ~AsyncBuffer() {
        infra::aligned_free(buffer_[0]);
        infra::aligned_free(buffer_[1]);
        infra::aligned_free(buffer_[2]);
    }

    bool init_status() {
        return init_status_;
    }

    T* start_write() {
        std::unique_lock<std::mutex> lock(mut_);
        while (true) {
            const uint8_t cur_buffer_write = buffer_stat_.next_buffer_write_;
            if (buffer_stat_.accessed_[cur_buffer_write] &&
                buffer_stat_.write_count_[cur_buffer_write] == 0 &&
                buffer_stat_.read_count_[cur_buffer_write] == 0 &&
                (!buffer_stat_.eof_[cur_buffer_write])) {
                buffer_stat_.write_count_[cur_buffer_write] += 1;
                buffer_stat_.accessed_[cur_buffer_write] = false;

                return buffer_[cur_buffer_write];
            }
            wcv_.wait(lock);
        }
    }

    /*set current buffer to EOF
     * Please don't call this if the stream to read is not end;
     */
    void set_eof() {
        std::lock_guard<std::mutex> lock(mut_);
        buffer_stat_.eof_[buffer_stat_.next_buffer_write_] = true;
    }

    void end_write() {
        std::lock_guard<std::mutex> lock(mut_);
        uint8_t cur_buffer_write = buffer_stat_.next_buffer_write_;
        buffer_stat_.write_count_[cur_buffer_write] -= 1;
        if (!buffer_stat_.eof_[cur_buffer_write]) {
            buffer_stat_.next_buffer_write_ = (cur_buffer_write + 1) % 3;
        }
        rcv_.notify_one();
    }

    std::tuple<T*, bool> start_read() {
        std::unique_lock<std::mutex> lock(mut_);
        while (true) {
            const uint8_t cur_buffer_read = buffer_stat_.next_buffer_read_;
            if (buffer_stat_.write_count_[cur_buffer_read] == 0 && !buffer_stat_.accessed_[cur_buffer_read]) {
                buffer_stat_.read_count_[cur_buffer_read] += 1;
                return std::tuple<T*, bool>{buffer_[cur_buffer_read], buffer_stat_.eof_[cur_buffer_read]};
            }
            rcv_.wait(lock);
        }
    }

    void end_read() {
        std::lock_guard<std::mutex> lock(mut_);
        uint8_t cur_buffer_read = buffer_stat_.next_buffer_read_;
        buffer_stat_.read_count_[cur_buffer_read] -= 1;
        if ((buffer_stat_.read_count_[cur_buffer_read] == 0) && (!buffer_stat_.eof_[cur_buffer_read])) {
            buffer_stat_.next_buffer_read_ = (cur_buffer_read + 1) % 3;
            buffer_stat_.accessed_[cur_buffer_read] = true;
        }
        wcv_.notify_one();
    }

  private:
    std::mutex mut_;
    BufferStat buffer_stat_;
    std::condition_variable rcv_, wcv_;
    T* buffer_[3] = {nullptr, nullptr, nullptr};
    bool init_status_ = false;
};
