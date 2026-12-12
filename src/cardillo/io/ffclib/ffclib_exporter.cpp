#include "ffclib_exporter.hpp"

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "../../physics/assembly/dynamics_assembler.hpp"
#include "../../physics/solver/natural_map.hpp"
#include "../../physics/solver/solver_base.hpp"

#ifndef CARDILLO_GIT_DESCRIBE
#define CARDILLO_GIT_DESCRIBE "unknown"
#endif

namespace cardillo::io::ffclib_export {

namespace {

std::string sci(double x) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "%.3g", x);
    return buf;
}

}  // namespace

Exporter::Exporter(const config::Config& cfg) : m_cfg(cfg) {
    if (cfg.moreau_implicit_gyroscopy)
        throw std::runtime_error("ffclib export: moreau.implicit_gyroscopy = true is not supported (the exported balance has explicit gyroscopic forces and a diagonal mass matrix)");
    std::filesystem::create_directories(cfg.ffclib_folder);
}

void Exporter::beforeSolve(const physics::DynamicsAssembler& dyn) {
    ++m_step;
    if (dyn.numContacts() > 0) m_warm_start = warmStart(dyn);
}

void Exporter::afterSolve(physics::DynamicsAssembler& dyn, const VectorXr& u, real_t dt, real_t theta, const solver::SolverBase& solver, const std::optional<solver::StepResidual>& residual,
                          real_t solve_seconds) {
    const real_t t = m_time;
    m_time += dt;
    if (dyn.numContacts() == 0) return;

    // Once max_exports files are kept, only a step harder than the easiest of them is written; that one goes
    // (among equally easy ones the latest step).
    const int iterations = solver.lastIterations();
    const auto easiest = std::min_element(m_kept.begin(), m_kept.end(), [](const Kept& a, const Kept& b) { return a.iterations < b.iterations || (a.iterations == b.iterations && a.step > b.step); });
    const bool full = static_cast<int>(m_kept.size()) >= m_cfg.ffclib_max_exports;
    if (full && iterations <= easiest->iterations) return;

    ::ffclib::Record rec = capture(dyn, u, m_warm_start, dt, theta);
    const ::ffclib::Problem& pb = rec.problem;
    if (pb.nc() < std::max(1, m_cfg.ffclib_min_contacts)) return;

    // The engine's final check of this step, evaluated here if solver.final_check is off.
    const solver::StepResidual check = residual ? *residual : solver::stepResidual(dyn, u, solver.contactLaw(), dt, theta);
    const std::string law = solver.contactLaw() == solver::ContactLaw::Coulomb ? "coulomb" : "convexified";
    const std::string scene = m_cfg.scene_name.empty() ? std::string("CardilloCxx") : m_cfg.scene_name;
    rec.info.title = scene + " step " + std::to_string(m_step);
    rec.info.description =
        "CardilloCxx " + std::string(CARDILLO_GIT_DESCRIBE) + ", one step of the Moreau-theta scheme: scene " + scene + ", step " + std::to_string(m_step) + " (t = " + sci(t) + " s, h = " + sci(dt) +
        " s, theta = " + sci(theta) + "). Solution: " + solver.name() + " (" + law + " law, " + std::to_string(iterations) + " iterations, natural map " + sci(check.contact) +
        " m/s); guess 1: its warm start (v_n, percussions of the previous step). SI units; rigid bodies (v, omega) with omega in " + "the body basis; r and lambda are percussions (N s).";

    char name[64];
    std::snprintf(name, sizeof name, "_%06lld.hdf5", static_cast<long long>(m_step));
    const std::string file = m_cfg.outputPrefix() + name;
    const std::filesystem::path folder(m_cfg.ffclib_folder);
    ::ffclib::write((folder / file).string(), rec);

    std::ostringstream row;
    const double sizeMB = static_cast<double>(std::filesystem::file_size(folder / file)) / (1024.0 * 1024.0);
    row << file << ',' << scene << ',' << m_step << ',' << t << ',' << dt << ',' << theta << ',' << pb.nv() << ',' << pb.nc() << ',' << pb.nb() << ',' << pb.M.nonZeros() << ',' << pb.H.nonZeros()
        << ',' << pb.G.nonZeros() << ',' << pb.C.nonZeros() << ',' << sizeMB << ',' << solver.name() << ',' << law << ',' << iterations << ',' << solve_seconds << ',' << check.contact << ','
        << check.coulomb << ',' << check.bilateral;
    if (full) {
        std::filesystem::remove(folder / easiest->file);
        *easiest = Kept{m_step, iterations, file, row.str()};
    } else {
        m_kept.push_back(Kept{m_step, iterations, file, row.str()});
    }
    writeManifest();
}

std::vector<std::int64_t> Exporter::keptSteps() const {
    std::vector<std::int64_t> steps;
    for (const Kept& k : m_kept) steps.push_back(k.step);
    std::sort(steps.begin(), steps.end());
    return steps;
}

// Rewritten as a whole (through a temporary file), so that it always lists exactly the kept files, in step order.
void Exporter::writeManifest() const {
    std::vector<const Kept*> rows;
    for (const Kept& k : m_kept) rows.push_back(&k);
    std::sort(rows.begin(), rows.end(), [](const Kept* a, const Kept* b) { return a->step < b->step; });
    const std::filesystem::path folder(m_cfg.ffclib_folder);
    const std::filesystem::path tmp = folder / "manifest.csv.tmp";
    {
        std::ofstream out(tmp, std::ios::trunc);
        if (!out) throw std::runtime_error("ffclib export: cannot write " + tmp.string());
        out << "file,family,step,time,h,theta,nv,nc,nb,nnz_M,nnz_H,nnz_G,nnz_C,size_MB,solver,law,iterations,solve_seconds,natural_map,natural_map_coulomb,bilateral\n";
        for (const Kept* k : rows) out << k->manifest_row << '\n';
    }
    std::filesystem::rename(tmp, folder / "manifest.csv");
}

}  // namespace cardillo::io::ffclib_export
