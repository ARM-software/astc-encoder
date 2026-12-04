// SPDX-License-Identifier: Apache-2.0
// ----------------------------------------------------------------------------
// Copyright 2026 Arm Limited
//
// Licensed under the Apache License, Version 2.0 (the "License"); you may not
// use this file except in compliance with the License. You may obtain a copy
// of the License at:
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS, WITHOUT
// WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied. See the
// License for the specific language governing permissions and limitations
// under the License.
// ----------------------------------------------------------------------------

/** @brief Persistent codec workers for the image test runner. */

#ifndef ASTCENC_IMAGE_TEST_WORKER_POOL_INCLUDED
#define ASTCENC_IMAGE_TEST_WORKER_POOL_INCLUDED

#include "astcenc.h"

#include <algorithm>
#include <condition_variable>
#include <mutex>
#include <system_error>
#include <thread>
#include <vector>

/** @brief A fixed team of workers for one synchronous codec operation at a time. */
class image_test_workers
{
public:
	/**
	 * @brief Start the requested workers, using the caller for single-threaded operation.
	 *
	 * @param count   The requested number of workers.
	 */
	explicit image_test_workers(
		int count
	) {
		if (count <= 1)
		{
			return;
		}

		m_workers.reserve(static_cast<size_t>(count));
		try
		{
			for (int index = 0; index < count; index++)
			{
				m_workers.emplace_back(&image_test_workers::worker_loop, this, index);
			}
		}
		catch (const std::system_error&)
		{
			// Keep the workers that started successfully
		}
		catch (...)
		{
			stop();
			throw;
		}

		std::unique_lock lock(m_mutex);

		m_work_done.wait(lock, [&] { return m_ready_workers == m_workers.size(); });
	}

	/** @brief Wake and join all workers. */
	~image_test_workers()
	{
		stop();
	}

	/**
	 * @brief Get the number of active codec workers.
	 *
	 * @return The number of workers, including the caller in single-threaded mode.
	 */
	int count() const
	{
		return std::max(1, static_cast<int>(m_workers.size()));
	}

	/**
	 * @brief Run a codec operation on every worker and wait for completion.
	 *
	 * @param operation   The function to invoke with each worker index.
	 *
	 * @return The codec status.
	 */
	template<typename F>
	astcenc_error run(
		F operation
	) {
		if (m_workers.empty())
		{
			return operation(0);
		}

		std::unique_lock lock(m_mutex);

		m_operation = [](void* data, size_t index) {
			return (*static_cast<F*>(data))(index);
		};

		m_operation_data = &operation;
		m_status = ASTCENC_SUCCESS;
		m_remaining = m_workers.size();
		m_generation++;
		m_work_ready.notify_all();
		m_work_done.wait(lock, [&] { return m_remaining == 0; });
		return m_status;
	}

private:
	/** @brief The worker threads and their stable codec indices. */
	std::vector<std::thread> m_workers;

	/** @brief Mutex protecting dispatch and completion state. */
	std::mutex m_mutex;

	/** @brief Notification of a new operation or shutdown. */
	std::condition_variable m_work_ready;

	/** @brief Notification of worker startup or operation completion. */
	std::condition_variable m_work_done;

	/** @brief The callable for the current codec operation. */
	astcenc_error (*m_operation)(void*, size_t) {};

	/** @brief The callable's state, owned by the dispatching thread. */
	void* m_operation_data {};

	/** @brief Any codec error reported by a worker. */
	astcenc_error m_status { ASTCENC_SUCCESS };

	/** @brief Number of workers ready to accept work. */
	size_t m_ready_workers {};

	/** @brief Number of workers still running the current operation. */
	size_t m_remaining {};

	/** @brief Sequence number of the current operation. */
	size_t m_generation {};

	/** @brief Whether workers should exit. */
	bool m_is_stopping {};

	/**
	 * @brief Wait for codec operations until shutdown.
	 *
	 * @param index   The worker's codec index.
	 */
	void worker_loop(
		int index
	) {
		size_t generation = 0;
		std::unique_lock lock(m_mutex);

		m_ready_workers++;
		m_work_done.notify_one();
		for (;;)
		{
			m_work_ready.wait(lock, [&] { return m_is_stopping || (generation != m_generation); });
			if (m_is_stopping)
			{
				return;
			}

			generation = m_generation;
			auto operation = m_operation;
			void* data = m_operation_data;
			lock.unlock();
			astcenc_error status = operation(data, static_cast<size_t>(index));
			lock.lock();
			if (status != ASTCENC_SUCCESS)
			{
				m_status = status;
			}

			if (--m_remaining == 0)
			{
				m_work_done.notify_one();
			}
		}
	}

	/** @brief Stop all workers, including those started before a construction failure. */
	void stop()
	{
		{
			std::lock_guard lock(m_mutex);

			m_is_stopping = true;
		}

		m_work_ready.notify_all();
		for (auto& worker : m_workers)
		{
			worker.join();
		}
	}
};

#endif
