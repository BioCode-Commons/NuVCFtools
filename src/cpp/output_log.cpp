/*
 * log.cpp
 *
 *  Created on: Nov 11, 2009
 *      Author: Adam Auton
 *      ($Revision: 66 $)
 */

#include "output_log.h"
#include "warning_cache.h"
#include <cstring>
#include <mutex>

namespace {
struct warning_history {
	std::mutex mutex;
	warning_cache cache;
};
warning_history &shared_warning_history()
{
	static warning_history history;
	return history;
}
}


output_log::output_log()
{
	output_to_screen = true;
	output_to_file = true;
}

void output_log::open(bool stout, bool sterr, const string &filename_prefix)
{
	if (stout)
	{
		output_to_screen = false;
		output_to_file = true;
	}

	if (sterr)
	{
		output_to_screen = true;
		output_to_file = false;
	}

	if (output_to_file)
		LOG.open((filename_prefix + ".log").c_str(), ios::out);
}

void output_log::close()
{
	LOG.close();
}

void output_log::printLOG(string s)
{
	if (output_to_file)
		LOG << s; LOG.flush();
	if (output_to_screen)
		cerr << s; cerr.flush();
}

void output_log::error(string err_msg, int error_code)
{
	printLOG("Error: " + err_msg + "\n");
	exit(error_code);
}


void output_log::error(string err_msg, double value1, double value2, int error_code)
{
	printLOG("Error: " + err_msg + "\n");
	stringstream ss;
	ss << "Value1=" << value1 << " Value2=" << value2 << endl;
	printLOG(ss.str());
	exit(error_code);
}

void output_log::warning(string err_msg)
{
	printLOG(err_msg + "\n");
}

void output_log::one_off_warning(string err_msg)
{
	const char *failure = NULL;
	int system_error = 0;
	{
		warning_history &history = shared_warning_history();
		std::lock_guard<std::mutex> guard(history.mutex);
		try {
			if (!history.cache.contains(err_msg)) {
				// Preserve lookup, print, then remember, including on spill failure.
				printLOG(err_msg + "\n");
				history.cache.remember(err_msg);
			}
		} catch (const warning_cache_failure &e) {
			failure = e.what();
			system_error = e.system_error();
		}
	}
	// LOG.error exits the process. Release the cache lock before fatal reporting
	// and atexit cleanup; never fall back to an unlimited in-memory warning set.
	if (failure != NULL) {
		string message = "Cannot retain exact warning history within its memory limit: ";
		message += failure;
		if (system_error != 0) message += string(": ") + std::strerror(system_error);
		error(message);
	}
}

void output_log::configure_warning_cache(const string &temporary_directory, const string &output_prefix)
{
	warning_history &history = shared_warning_history();
	std::lock_guard<std::mutex> guard(history.mutex);
	history.cache.configure(temporary_directory, output_prefix);
}

string output_log::int2str(int n)
{
  std::ostringstream s2( std::stringstream::out );
  s2 << n;
  return s2.str();
}

string output_log::longint2str(long int n)
{
  std::ostringstream s2( std::stringstream::out );
  s2 << n;
  return s2.str();
}

string output_log::dbl2str(double n, int prc)
{
  std::ostringstream s2;
  if ( prc > 0 )
    s2.precision(prc);
  s2 << n;
  return s2.str();
}

string output_log::dbl2str_fixed(double n, int prc)
{
  std::ostringstream s2;
  s2 << setiosflags( ios::fixed );
  if ( prc > 0 )
    s2.precision(prc);
  s2 << n;
  return s2.str();
}
