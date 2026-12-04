#define private public
#include "infra/ThreadPool.h"
#undef private

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <functional>
#include <iostream>
#include <mutex>
#include <queue>
#include <thread>
#include <vector>

namespace {

int failures = 0;

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << "FAIL: " << message << std::endl;
    ++failures;
    return false;
}

} // namespace

int main() {
    ThreadPool* pool = ThreadPool::get_pool(2);
    if (!check(pool == ThreadPool::get_pool(), "thread pool singleton changed")) {
        return 1;
    }
    if (!check(pool->get_thread_count() == 2,
               "thread pool ignored the requested thread count")) {
        return 1;
    }

    constexpr int JOB_COUNT = 32;
    std::atomic<int> completed{0};
    for (int index = 0; index < JOB_COUNT; ++index) {
        pool->add_job([&completed] {
            completed.fetch_add(1, std::memory_order_relaxed);
        });
    }
    pool->wait_all();
    if (!check(completed.load(std::memory_order_relaxed) == JOB_COUNT,
               "thread pool did not complete every job")) {
        return 1;
    }
    if (!check(pool->get_remain_count() == 0,
               "thread pool still reported pending jobs")) {
        return 1;
    }

    // JoinAll only stops the workers when the exit flag is set while it is
    // waiting for them. JoinAll clears the flag check first, so set it after
    // the joiner has entered and wake the workers a second time.
    std::atomic<bool> joining{false};
    std::thread joiner([&] {
        joining.store(true, std::memory_order_release);
        pool->join_all();
    });
    while (!joining.load(std::memory_order_acquire)) std::this_thread::yield();
    std::this_thread::sleep_for(std::chrono::milliseconds(100));
    {
        std::lock_guard<std::mutex> lock(pool->mutex_queue_);
        pool->is_exit_mainloop_ = true;
    }
    pool->cond_job_avail_.notify_all();
    joiner.join();

    bool joined = true;
    for (std::thread& thread : pool->threads_) {
        if (thread.joinable()) {
            thread.join();
            joined = false;
        }
    }
    check(joined, "JoinAll returned before it joined every worker");

    // A second call takes the early return now that the workers have exited.
    pool->join_all();
    check(pool->get_remain_count() == 0,
          "JoinAll changed the remaining job count");

    if (failures != 0) {
        std::cerr << failures << " check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "all thread pool edge checks passed" << std::endl;
    return 0;
}
