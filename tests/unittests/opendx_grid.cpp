// Read and write grids as OpenDX files: the file constructor must store values as read (no virtual
// dispatch during construction), and read_opendx() must go through the virtual value_input(),
// as read_multicol() does

#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvargrid.h"
#include "colvargrid_def.h"


namespace {

int failures = 0;

void check(bool condition, std::string const &message)
{
  if (!condition) {
    std::cerr << "FAILED: " << message << "\n";
    failures++;
  }
}

bool close(cvm::real a, cvm::real b)
{
  return std::fabs(a - b) < 1.0e-12;
}

/// Grid whose internal representation is twice the value in the file
class doubling_grid : public colvar_grid<cvm::real> {
public:
  doubling_grid(colvarmodule *cvmodule_in, std::string const &filename)
    : colvar_grid<cvm::real>(cvmodule_in, filename, 1)
  {}

  void value_input(std::vector<int> const &ix, cvm::real const &t, size_t const &imult = 0,
                   bool add = false) override
  {
    colvar_grid<cvm::real>::value_input(ix, 2.0 * t, imult, add);
  }
};

/// Value stored in the test file at grid point (i, j)
cvm::real file_value(int i, int j)
{
  return 1.0 + 2 * i + j;
}

/// Check that the grid holds the values of the test file, times factor
void check_values(colvar_grid<cvm::real> const &grid, cvm::real factor, std::string const &label)
{
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 2; j++) {
      std::vector<int> const ix = {i, j};
      check(close(grid.value(ix), factor * file_value(i, j)),
            label + ": value at (" + cvm::to_str(i) + ", " + cvm::to_str(j) + ") is " +
                cvm::to_str(grid.value(ix)) + ", expected " +
                cvm::to_str(factor * file_value(i, j)));
    }
  }
}

void check_definition(colvar_grid<cvm::real> const &grid, std::string const &label)
{
  check(grid.nd == 2, label + ": number of dimensions");
  check(grid.nx == std::vector<int>({3, 2}), label + ": number of points");
  check(grid.widths.size() == 2 && close(grid.widths[0], 1.0) && close(grid.widths[1], 2.0),
        label + ": widths");
  // The OpenDX origin is the center of the first bin
  check(grid.lower_boundaries.size() == 2 &&
            close(grid.lower_boundaries[0].real_value, 0.0) &&
            close(grid.lower_boundaries[1].real_value, -1.0),
        label + ": lower boundaries");
}

} // namespace


int main(int argc, char *argv[])
{
  colvarproxy *proxy = new colvarproxy();
  proxy->cvmodule = new colvarmodule(proxy);
  colvarmodule *cvmodule = proxy->cvmodule;

  std::string const input_file = "opendx_grid_in.dx";
  std::string const output_file = "opendx_grid_out.dx";

  {
    std::ofstream os(input_file);
    os << "# 2D test grid\n"
       << "object 1 class gridpositions counts 3 2\n"
       << "origin 0.5 0.0\n"
       << "delta 1.0 0.0\n"
       << "delta 0.0 2.0\n"
       << "object 2 class gridconnections counts 3 2\n"
       << "object 3 class array type double rank 0 items 6 data follows\n";
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 2; j++) {
        os << file_value(i, j) << "\n";
      }
    }
    os << "object \"collective variables scalar field\" class field\n";
  }

  // Constructor: values stored as read
  colvar_grid<cvm::real> grid(cvmodule, input_file);
  check_definition(grid, "constructor");
  check_values(grid, 1.0, "constructor");

  // read_opendx() into an existing grid, adding to its values
  {
    std::ifstream is(input_file);
    grid.read_opendx(is, true);
  }
  check_values(grid, 2.0, "read_opendx(add)");

  // Round trip through write_opendx()
  grid.write_opendx(output_file, "test grid");
  colvar_grid<cvm::real> grid_rt(cvmodule, output_file);
  check_definition(grid_rt, "round trip");
  check_values(grid_rt, 2.0, "round trip");

  // Derived class: the constructor does not dispatch to value_input(), read_opendx() does
  doubling_grid dgrid(cvmodule, input_file);
  check_values(dgrid, 1.0, "derived constructor");
  {
    std::ifstream is(input_file);
    dgrid.read_opendx(is);
  }
  check_values(dgrid, 2.0, "derived read_opendx");

  // Two values per grid point (e.g. a gradient grid), in the standard OpenDX form ("items"
  // counts grid points, "shape" values per point) and in the form written by earlier versions
  // ("items" counts all values, no "shape"); both must be read the same way
  std::string const vector_input_file = "opendx_grid_vector_in.dx";
  std::string const legacy_input_file = "opendx_grid_vector_legacy_in.dx";
  std::string const vector_output_file = "opendx_grid_vector_out.dx";

  auto write_vector_file = [](std::string const &filename, std::string const &array_line) {
    std::ofstream os(filename);
    os << "object 1 class gridpositions counts 3 2\n"
       << "origin 0.5 0.0\n"
       << "delta 1.0 0.0\n"
       << "delta 0.0 2.0\n"
       << "object 2 class gridconnections counts 3 2\n"
       << array_line << "\n";
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 2; j++) {
        os << file_value(i, j) << " " << -file_value(i, j) << "\n";
      }
    }
  };
  write_vector_file(vector_input_file,
                    "object 3 class array type double rank 1 shape 2 items 6 data follows");
  write_vector_file(legacy_input_file,
                    "object 3 class array type double rank 0 items 12 data follows");

  auto check_vector_values = [](colvar_grid<cvm::real> const &vgrid, cvm::real factor,
                                std::string const &label) {
    check(vgrid.multiplicity() == 2, label + ": multiplicity");
    if (vgrid.multiplicity() != 2) return;
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 2; j++) {
        std::vector<int> const ix = {i, j};
        check(close(vgrid.value(ix, 0), factor * file_value(i, j)) &&
                  close(vgrid.value(ix, 1), -factor * file_value(i, j)),
              label + ": values at (" + cvm::to_str(i) + ", " + cvm::to_str(j) + ")");
      }
    }
  };

  colvar_grid<cvm::real> vgrid(cvmodule, vector_input_file, 0);
  check_definition(vgrid, "vector constructor");
  check_vector_values(vgrid, 1.0, "vector constructor");

  colvar_grid<cvm::real> lgrid(cvmodule, legacy_input_file, 0);
  check_definition(lgrid, "legacy vector constructor");
  check_vector_values(lgrid, 1.0, "legacy vector constructor");
  {
    std::ifstream is(legacy_input_file);
    lgrid.read_opendx(is, true);
  }
  check_vector_values(lgrid, 2.0, "legacy vector read_opendx(add)");

  vgrid.write_opendx(vector_output_file, "test vector grid");
  {
    // The writer uses the standard form
    std::ifstream is(vector_output_file);
    std::string line, array_line;
    while (std::getline(is, line)) {
      if (line.find("class array") != std::string::npos) array_line = line;
    }
    check(array_line.find("rank 1 shape 2 items 6 data follows") != std::string::npos,
          "vector write_opendx: array header is \"" + array_line + "\"");
  }
  colvar_grid<cvm::real> vgrid_rt(cvmodule, vector_output_file, 0);
  check_definition(vgrid_rt, "vector round trip");
  check_vector_values(vgrid_rt, 1.0, "vector round trip");

  {
    std::ifstream is(vector_output_file);
    vgrid_rt.read_opendx(is, true);
  }
  check_vector_values(vgrid_rt, 2.0, "vector read_opendx(add)");

  check(cvmodule->get_error() == COLVARS_OK, "no error raised");

  proxy->remove_file(input_file);
  proxy->remove_file(output_file);
  proxy->remove_file(vector_input_file);
  proxy->remove_file(legacy_input_file);
  proxy->remove_file(vector_output_file);

  if (failures > 0) {
    std::cerr << failures << " check(s) failed.\n";
    return 1;
  }
  return 0;
}
