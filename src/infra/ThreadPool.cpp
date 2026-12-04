/*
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

#include "infra/ThreadPool.h"

#include <cstddef>
#include <functional>
#include <mutex>
#include <thread>
#include <vector>

ThreadPool* ThreadPool::instance_ = nullptr;

ThreadPool* ThreadPool::get_pool(int thread_count) {
    if (instance_ == nullptr) {
        instance_ = new ThreadPool(thread_count);
    }
    return instance_;
}

ThreadPool::ThreadPool(int thread_count) {
    num_job_left_ = 0;
    is_exit_mainloop_ = false;
    threads_ = std::vector<std::thread>(thread_count);

    for (int i = 0; i != thread_count; i++) {
        threads_[i] = std::thread([this] {
            this->main_loop();
        });
    }
}

void ThreadPool::add_job(std::function<void(void)> job_function) {
    {
        std::lock_guard<std::mutex> lock(mutex_queue_);
        thread_queue_.emplace(job_function);
    }
    {
        std::lock_guard<std::mutex> lock(mutex_job_left_);
        num_job_left_++;
    }
    cond_job_avail_.notify_one();
}

void ThreadPool::join_all() {
    {
        std::lock_guard<std::mutex> lock(mutex_queue_);
        if (is_exit_mainloop_) {
            return;
        }
    }

    cond_job_avail_.notify_all();

    for (auto& thread : threads_) {
        if (thread.joinable()) {
            thread.join();
        }
    }
}

void ThreadPool::wait_all() {
    std::unique_lock<std::mutex> lock(mutex_job_left_);
    if (num_job_left_ > 0) {
        cond_wait_.wait(lock, [this] {
            return num_job_left_ == 0;
        });
    }
}

int ThreadPool::get_remain_count() {
    std::unique_lock<std::mutex> lock(mutex_job_left_);
    return num_job_left_;
}

int ThreadPool::get_thread_count() {
    return threads_.size();
}

void ThreadPool::main_loop() {
    std::function<void(void)> job_function;
    while (true) {
        {
            std::unique_lock<std::mutex> lock(mutex_queue_);
            if (is_exit_mainloop_) {
                return;
            }

            cond_job_avail_.wait(lock, [this] {
                return thread_queue_.size() > 0 || is_exit_mainloop_;
            });

            if (is_exit_mainloop_) {
                return;
            }

            job_function = thread_queue_.front();
            thread_queue_.pop();
        }

        job_function();

        {
            std::lock_guard<std::mutex> lock(mutex_job_left_);
            num_job_left_--;
        }

        cond_wait_.notify_one();
    }
}
