#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <CLI/CLI.hpp>
#include <geogram/basic/command_line_args.h>
#include <geolio/CubeCover/algohex_cubecover.h>
#include <geolio/io/fra_io.h>

namespace fs = std::filesystem;
using geolio::CubeCover;

#ifdef USE_ALGOHEX_CUBECOVER
constexpr auto program = "AlgoHexCubeCover";
constexpr auto name = "algohex_uvw";
#else
constexpr auto program = "CubeCover";
constexpr auto name = "cubecover_uvw";
#endif

// Geolio's HEXEX handler currently only reads this layout.
static void save_hexex(const fs::path& path, const GEO::Mesh& mesh,
                       const GEO::Attribute<GEO::vec3>& uvw) {
    std::ofstream out(path);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out << std::setprecision(17) << mesh.vertices.nb() << '\n';
    for (auto v : mesh.vertices)
        out << mesh.vertices.point(v) << '\n';
    out << mesh.cells.nb() << '\n';
    for (auto c : mesh.cells) {
        for (GEO::index_t i = 0; i < 4; ++i)
            out << mesh.cells.vertex(c, i) << ' ';
        for (GEO::index_t i = 0; i < 4; ++i)
            out << uvw[mesh.cells.corner(c, i)] << (i == 3 ? '\n' : ' ');
    }
    out.close();
}

int main(int argc, char** argv) try {
    CLI::App app{"Fit cell-corner UVW coordinates to a tetrahedral frame field using Geolio " + std::string(program) + "."};
    argv = app.ensure_utf8(argv);
    std::string input, field, output, mode = "igm";
    double scale = 1.0;
    bool boundary = false, singular = false;
    app.add_option("-i,--in-mesh,--i-mesh", input, "Tetrahedral mesh")->required()->check(CLI::ExistingFile);
    app.add_option("-f,--in-frame,--i-frame,--in-fra", field, "FRA with one frame per tetrahedron")
        ->required()->check(CLI::ExistingFile);
    app.add_option("-o,--out", output,
                   "Output file or directory. Append .hexex if missing. Default: <input stem>.hexex");
    app.add_option("-s,--scale", scale, "Positive gradient multiplier")->capture_default_str();
#ifdef USE_ALGOHEX_CUBECOVER
    int target = 0, passes = 1, repair = 30;
    double weight = 4.0;
    app.add_option("--target-hex-cells", target, "Size by positive target hex count")
        ->check(CLI::PositiveNumber)->excludes("--scale");
    app.add_option("--max-stiffening-iters", passes, "Maximum quadratic solves including the first")
        ->check(CLI::PositiveNumber)->capture_default_str();
    app.add_option("--stiffening-weight", weight, "Invalid-cell weight multiplier (>= 1)")
        ->capture_default_str();
    app.add_option("--repair-iterations", repair, "Steps per nonlinear repair pass (0 disables repair)")
        ->check(CLI::NonNegativeNumber)->capture_default_str();
#endif
    app.add_option("--mode", mode, "Parameterization constraints")
        ->check(CLI::IsMember({"seamless", "grid", "igm"}))->capture_default_str();
    app.add_flag("--align-boundary", boundary, "Align boundary coordinates (always on for igm)");
    app.add_flag("--align-singular-edges", singular, "Snap singular edges (always on for igm)");
#if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
    std::string solver = "comiso";
    app.add_option("--solver", solver, "Integer rounding strategy")
        ->check(CLI::IsMember({"eigen", "comiso"}))->capture_default_str();
#endif
    CLI11_PARSE(app, argc, argv);

    if (!std::isfinite(scale) || scale <= 0)
        throw std::invalid_argument("Scale must be finite and positive.");
#ifdef USE_ALGOHEX_CUBECOVER
    if (!std::isfinite(weight) || weight < 1)
        throw std::invalid_argument("Stiffening weight must be finite and at least 1.");
#endif
    fs::path path(output);
    if (path.empty() || fs::is_directory(path) || !path.has_filename()) {
        path /= fs::path(input).stem();
        path += ".hexex";
    } else if (path.extension() != ".hexex") {
        path += ".hexex";
    }
    if (fs::exists(path) && (fs::equivalent(path, input) || fs::equivalent(path, field)))
        throw std::invalid_argument("Output would overwrite an input.");

    GEO::initialize(GEO::GEOGRAM_INSTALL_ALL);
    GEO::CmdLine::import_arg_group("standard");
    GEO::CmdLine::import_arg_group("algo");
    GEO::Mesh mesh;
    if (!mesh.load(input))
        throw std::runtime_error("Cannot load " + input);
    if (!mesh.cells.nb() || !mesh.cells.are_simplices() || mesh.vertices.dimension() != 3)
        throw std::invalid_argument("Expected a nonempty 3D tetrahedral mesh.");
    mesh.vertices.set_double_precision();

    GEO::index_t axes;
    std::vector<double> frames;
    if (!geolio::fra_load(field, axes, frames) || axes != 3 ||
        frames.size() != std::size_t(mesh.cells.nb()) * 9)
        throw std::invalid_argument("Expected one three-axis frame per tetrahedron (" +
                                    std::to_string(mesh.cells.nb()) + " frames).");

    auto& attributes = mesh.cell_corners.attributes();
    if (attributes.is_defined(name) && !GEO::Attribute<GEO::vec3>::is_defined(attributes, name))
        throw std::invalid_argument("Incompatible cell_corners." + std::string(name) + " attribute.");
    GEO::Attribute<GEO::vec3> uvw(attributes, name);
#ifdef USE_ALGOHEX_CUBECOVER
    geolio::AlgoHexCubeCover cover(mesh, uvw);
    if (target)
        cover.target_hex_cells = target;
    cover.max_stiffening_iters = passes;
    cover.stiffening_weight = weight;
    cover.repair_iterations = repair;
#else
    CubeCover cover(mesh, uvw);
#endif
    cover.scale = scale;
    cover.mode = mode == "igm" ? CubeCover::Mode::IntegerGridMap :
                 mode == "grid" ? CubeCover::Mode::GridAutomorphism : CubeCover::Mode::Seamless;
    cover.align_boundary = boundary;
    cover.align_singular_edges = singular;
#if defined(GEOLIO_ENABLE_COMISO) && GEOLIO_ENABLE_COMISO
    if (solver == "eigen")
        cover.integer_solver = CubeCover::IntegerSolver::EigenDirectRounding;
#endif
    cover.solve(frames);
    const auto invalid = cover.count_flipped_tets(true);
#ifdef USE_ALGOHEX_CUBECOVER
    if (target)
        std::cout << "RMS reference: original frame field before target sizing.\n";
#endif
    std::cout << "Tetrahedra: " << mesh.cells.nb()
              << "\nRMS gradient error: " << cover.parametrization_rms_error(frames)
              << "\nMinimum Jacobian determinant: " << cover.min_jacobian_determinant()
              << "\nInverted or flat tetrahedra: " << invalid << '\n';
    if (invalid)
        std::cerr << "Warning: the UVW map contains inverted or flat tetrahedra.\n";

    if (path.has_parent_path())
        fs::create_directories(path.parent_path());
    save_hexex(path, mesh, uvw);
    std::cout << "Saved " << path.string() << '\n';
    return 0;
} catch (const std::exception& error) {
    std::cerr << program << ": " << error.what() << '\n';
    return 1;
}
