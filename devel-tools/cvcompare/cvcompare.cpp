// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.

// Compare two text files token by token, with tolerances on floating-point numbers.
//
// - Tokens are compared in order, and both files must have the same number of them.
// - Tokens are separated by whitespace, including line breaks (whose positions may differ); the characters ( ) [ ] { } , = are tokens by themselves.
// - Floating-point numbers a and b match if |a-b| <= REL*max(|a|,|b|) or |a-b| <= ABS.
// - These comparisons use double precision: differences that it cannot represent are not detected.
// - Integers must have the same value, and any other text (including nan and inf) must be identical.
//
// Nothing is printed if the files match.
// Exit status: 0 if the files match, 1 if they do not, 2 for usage or input errors.

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>


namespace {

enum class token_type { integer, real, text };

struct token {
  std::string str;
  size_t line = 0, column = 0; // Counted from 1
  token_type type = token_type::text;
  double value = 0.0; // Only for numbers
};

struct options {
  double rel_tol = 1.0e-6;
  double abs_tol = 1.0e-12;
  size_t max_reports = 10;
  std::string ref_file, test_file;
};

/// Largest deviation found among mismatched numbers
struct max_deviation {
  double value = -1.0;
  size_t line = 0;
  void update(double new_value, size_t new_line)
  {
    if (new_value > value) {
      value = new_value;
      line = new_line;
    }
  }
};


void classify(token &t)
{
  std::string const &s = t.str;
  // Leaves out nan, inf and hexadecimal numbers, which strtod() would accept
  if (s.find_first_not_of("0123456789+-.eE") != std::string::npos ||
      s.find_first_of("0123456789") == std::string::npos) {
    return;
  }
  char *end = nullptr;
  double const value = std::strtod(s.c_str(), &end);
  if (end != s.c_str() + s.size()) {
    return;
  }
  bool const is_integer = s.find_first_of(".eE") == std::string::npos;
  // Integers are compared by their digits, and may be larger than any double
  if (!is_integer && !std::isfinite(value)) {
    return;
  }
  t.value = value;
  t.type = is_integer ? token_type::integer : token_type::real;
}


/// Read a file one token at a time
class token_reader {

public:

  explicit token_reader(std::string const &filename) : is_(filename) {}

  /// Whether the file could be opened, and no error occurred while reading it
  bool good() const { return is_.is_open() && !is_.bad(); }

  /// Read the next token, return false at the end of the file
  bool next(token &t)
  {
    static std::string const space(" \t\r\v\f");
    static std::string const punctuation("()[]{},=");
    while ((pos_ = line_.find_first_not_of(space, pos_)) == std::string::npos) {
      if (!std::getline(is_, line_)) {
        line_.clear();
        pos_ = 0;
        return false;
      }
      line_number_++;
      pos_ = 0;
    }
    size_t end = pos_ + 1;
    if (punctuation.find(line_[pos_]) == std::string::npos) {
      end = std::min(line_.find_first_of(space + punctuation, pos_), line_.size());
    }
    t = token();
    t.str = line_.substr(pos_, end - pos_);
    t.line = line_number_;
    t.column = pos_ + 1;
    classify(t);
    pos_ = end;
    return true;
  }

private:

  std::ifstream is_;
  std::string line_;
  size_t line_number_ = 0;
  size_t pos_ = 0;
};


/// Integer without redundant sign and leading zeros, to compare integers of any length
std::string normalize_integer(std::string const &s)
{
  size_t const first = s.find_first_not_of("+-0");
  if (first == std::string::npos) {
    return "0";
  }
  return (s[0] == '-' ? "-" : "") + s.substr(first);
}


class file_comparison {

public:

  explicit file_comparison(options const &opts) : opts_(opts) {}

  void compare(token_reader &ref_file, token_reader &test_file)
  {
    size_t ref_count = 0, test_count = 0;
    token ref, test;
    while (true) {
      bool const has_ref = ref_file.next(ref);
      bool const has_test = test_file.next(test);
      ref_count += has_ref;
      test_count += has_test;
      if (has_ref && has_test) {
        compare_tokens(ref, test);
      } else if (!has_ref && !has_test) {
        break;
      }
    }
    if (ref_count != test_count) {
      mismatches_++;
      // Always reported, because it may explain the other mismatches
      std::cout << "different number of tokens: " << ref_count << " in reference, " << test_count
                << " in test\n";
    }
  }

  /// Print a summary of the mismatches, if any, and return the exit status
  int finish() const
  {
    if (mismatches_ == 0) {
      return 0;
    }
    if (hidden_ > 0) {
      std::cout << "... " << hidden_ << " more not shown\n";
    }
    std::cout << "Mismatches: " << mismatches_ << " (relative tolerance " << opts_.rel_tol
              << ", absolute tolerance " << opts_.abs_tol << ").\n";
    if (max_rel_.line > 0) {
      std::cout << "Largest deviations among mismatched numbers: relative " << max_rel_.value
                << " (line " << max_rel_.line << "), absolute " << max_abs_.value << " (line "
                << max_abs_.line << ").\n";
    }
    return 1;
  }

private:

  /// Count a mismatch, and return whether it should be printed
  bool new_mismatch()
  {
    mismatches_++;
    if (mismatches_ > opts_.max_reports) {
      hidden_++;
      return false;
    }
    return true;
  }

  void compare_tokens(token const &ref, token const &test)
  {
    if (ref.str == test.str) {
      return;
    }
    bool const numbers = ref.type != token_type::text && test.type != token_type::text;
    double const abs_diff = std::fabs(ref.value - test.value);
    double const scale = std::max(std::fabs(ref.value), std::fabs(test.value));
    if (numbers) {
      if (ref.type == token_type::integer && test.type == token_type::integer) {
        if (normalize_integer(ref.str) == normalize_integer(test.str)) {
          return;
        }
      } else if (std::isfinite(abs_diff) &&
                 (abs_diff <= opts_.rel_tol * scale || abs_diff <= opts_.abs_tol)) {
        return;
      }
    }
    double const rel_diff = scale > 0.0 ? abs_diff / scale : 0.0;
    if (numbers) {
      max_abs_.update(abs_diff, ref.line);
      max_rel_.update(rel_diff, ref.line);
    }
    if (new_mismatch()) {
      std::cout << "line " << ref.line << ", column " << ref.column << " (test: line " << test.line
                << ", column " << test.column << "): " << ref.str << " -> " << test.str;
      if (numbers) {
        std::cout << "  (absolute " << abs_diff << ", relative " << rel_diff << ")";
      }
      std::cout << "\n";
    }
  }

  options const opts_;
  size_t mismatches_ = 0;
  size_t hidden_ = 0;
  max_deviation max_abs_, max_rel_;
};


int usage(std::string const &error)
{
  std::cerr << "Error: " << error << "\n"
            << "Usage: cvcompare [-r REL] [-a ABS] [-n MAX_REPORTS] reference test\n"
            << "Numbers match if |a-b| <= REL*max(|a|,|b|) or |a-b| <= ABS "
            << "(defaults: 1e-6 and 1e-12).\n";
  return 2;
}


/// Read a finite, non-negative number
bool parse_number(std::string const &s, double &value)
{
  char *end = nullptr;
  value = std::strtod(s.c_str(), &end);
  return !s.empty() && *end == '\0' && std::isfinite(value) && value >= 0.0;
}


/// Read a non-negative integer
bool parse_count(std::string const &s, size_t &value)
{
  if (s.empty() || s.find_first_not_of("0123456789") != std::string::npos) {
    return false;
  }
  errno = 0;
  unsigned long long const n = std::strtoull(s.c_str(), nullptr, 10);
  if (errno == ERANGE || n > std::numeric_limits<size_t>::max()) {
    return false;
  }
  value = static_cast<size_t>(n);
  return true;
}

} // namespace


int main(int argc, char *argv[])
{
  options opts;
  std::vector<std::string> files;
  for (int i = 1; i < argc; i++) {
    std::string const arg(argv[i]);
    if (arg == "-n") {
      if (i + 1 >= argc || !parse_count(argv[++i], opts.max_reports)) {
        return usage("option " + arg + " requires a non-negative integer");
      }
    } else if (arg == "-r" || arg == "-a") {
      double value = 0.0;
      if (i + 1 >= argc || !parse_number(argv[++i], value)) {
        return usage("option " + arg + " requires a non-negative number");
      }
      if (arg == "-r") opts.rel_tol = value;
      if (arg == "-a") opts.abs_tol = value;
    } else if (arg.size() > 1 && arg[0] == '-') {
      return usage("unknown option " + arg);
    } else {
      files.push_back(arg);
    }
  }
  if (files.size() != 2) {
    return usage("two files are required");
  }

  token_reader ref(files[0]), test(files[1]);
  if (!ref.good() || !test.good()) {
    std::cerr << "Error: cannot open file " << (!ref.good() ? files[0] : files[1]) << "\n";
    return 2;
  }

  std::cout << std::setprecision(3);
  file_comparison comparison(opts);
  comparison.compare(ref, test);
  if (!ref.good() || !test.good()) {
    std::cerr << "Error: cannot read file " << (!ref.good() ? files[0] : files[1]) << "\n";
    return 2;
  }
  return comparison.finish();
}
