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

#include "infra/aligned_memory.hpp"

#include <chrono>
#include <condition_variable>
#include <mutex>
#include <tuple>

struct BufferStat {
    uint8_t write_count[3] = {0, 0, 0};
    uint8_t read_count[3] = {0, 0, 0};
    uint8_t nextBufferRead = 0;
    uint8_t nextBufferWrite = 0;
    bool eof[3] = {false, false, false};
    bool accessed[3] = {true, true, true};
};

template <typename T>
class AsyncBuffer {
  public:
    AsyncBuffer(uint64_t bufferSize) {
        uint64_t bufferRawSize = bufferSize * sizeof(T);
        int ret1 = posix_memalign((void**)&(buffer[0]), 64, bufferRawSize);
        int ret2 = posix_memalign((void**)&(buffer[1]), 64, bufferRawSize);
        int ret3 = posix_memalign((void**)&(buffer[2]), 64, bufferRawSize);
        if (ret1 != 0 || ret2 != 0 || ret3 != 0) {
            initStatus = false;
        } else {
            initStatus = true;
        }
    }

    ~AsyncBuffer() {
        posix_mem_free(buffer[0]);
        posix_mem_free(buffer[1]);
        posix_mem_free(buffer[2]);
    }

    bool init_status() {
        return initStatus;
    }

    T* start_write() {
        std::unique_lock<std::mutex> lock(mut);
        uint8_t curBufferWrite = buffer_stat_.nextBufferWrite;
        if (buffer_stat_.accessed[curBufferWrite] &&
            buffer_stat_.write_count[curBufferWrite] == 0 &&
            buffer_stat_.read_count[curBufferWrite] == 0 &&
            (!buffer_stat_.eof[curBufferWrite])) {
            buffer_stat_.write_count[curBufferWrite] += 1;
            buffer_stat_.accessed[curBufferWrite] = false;

            return buffer[curBufferWrite];
        } else {
            wcv.wait_for(lock, std::chrono::milliseconds(20000));
            lock.unlock();

            return start_write();
        }
    }

    /*set current buffer to EOF
     * Please don't call this if the stream to read is not end;
     */
    void setEOF() {
        std::lock_guard<std::mutex> lock(mut);
        buffer_stat_.eof[buffer_stat_.nextBufferWrite] = true;
    }

    void end_write() {
        std::lock_guard<std::mutex> lock(mut);
        uint8_t curBufferWrite = buffer_stat_.nextBufferWrite;
        buffer_stat_.write_count[curBufferWrite] -= 1;
        if (!buffer_stat_.eof[curBufferWrite]) {
            buffer_stat_.nextBufferWrite = (curBufferWrite + 1) % 3;
        }
        rcv.notify_one();
    }

    std::tuple<T*, bool> start_read() {
        std::unique_lock<std::mutex> lock(mut);
        uint8_t curBufferRead = buffer_stat_.nextBufferRead;
        if (buffer_stat_.write_count[curBufferRead] == 0 && !buffer_stat_.accessed[curBufferRead]) {
            buffer_stat_.read_count[curBufferRead] += 1;
            return std::tuple<T*, bool>{buffer[curBufferRead], buffer_stat_.eof[curBufferRead]};
        } else {
            rcv.wait_for(lock, std::chrono::milliseconds(5000));
            lock.unlock();

            return start_read();
        }
    }

    void end_read() {
        std::lock_guard<std::mutex> lock(mut);
        uint8_t curBufferRead = buffer_stat_.nextBufferRead;
        buffer_stat_.read_count[curBufferRead] -= 1;
        if ((buffer_stat_.read_count[curBufferRead] == 0) && (!buffer_stat_.eof[curBufferRead])) {
            buffer_stat_.nextBufferRead = (curBufferRead + 1) % 3;
            buffer_stat_.accessed[curBufferRead] = true;
        }
        wcv.notify_one();
    }

  private:
    std::mutex mut;
    BufferStat buffer_stat_;
    std::condition_variable rcv, wcv;
    T* buffer[3];
    bool initStatus;
};
