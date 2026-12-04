/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   Robust thread pool with C++11 only, cross platform.

   Singleton pattern to use in the whole program.

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/

#pragma once

#include <condition_variable>
#include <functional>
#include <mutex>
#include <queue>
#include <thread>
#include <vector>

#define THREADS (*ThreadPool::get_pool())
#define THREADS_P ThreadPool::get_pool()

class ThreadPool {
  public:
    static ThreadPool* get_pool(int thread_count = 5);
    void add_job(std::function<void(void)> job);
    void join_all();
    void wait_all();
    int get_remain_count();
    int get_thread_count();
    ~ThreadPool() {
        join_all();
    };

  private:
    explicit ThreadPool(int thread_count);
    ThreadPool(const ThreadPool&) {};
    ThreadPool& operator=(const ThreadPool&) {
        return *this;
    };

    static ThreadPool* instance_;

    void main_loop();

    std::vector<std::thread> threads_;

    std::queue<std::function<void(void)>> thread_queue_;
    std::mutex mutex_queue_;

    int num_job_left_ = 0;
    std::mutex mutex_job_left_;
    bool is_exit_mainloop_ = false;
    std::condition_variable cond_job_avail_;
    std::condition_variable cond_wait_;
};
