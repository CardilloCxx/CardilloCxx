#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "../../config/config.hpp"
#include "../../physics/integration/integration_base.hpp"
#include "ffclib_capture.hpp"

namespace cardillo::io::ffclib_export {

// Keeps the ffclib.max_exports hardest one-step problems of a run as ffclib files
// <ffclib.folder>/<output prefix>_<step>.hdf5, hardest meaning the most iterations of the solver. The first
// max_exports steps are written; afterwards a step that needs more iterations than the easiest kept one replaces it
// (its file is deleted). <ffclib.folder>/manifest.csv lists the kept files after every change (sizes, the solver
// and the engine's final check of the step). Title and description of each file name the scene, step, time, h,
// theta and solver. Step k is the step from t_k to t_k + h (k = 0 the first). Steps with fewer than
// ffclib.min_contacts contacts are skipped. The export only reads the assembler.
class Exporter : public integration::StepObserver {
   public:
    explicit Exporter(const config::Config& cfg);

    void beforeSolve(const physics::DynamicsAssembler& dyn) override;
    void afterSolve(physics::DynamicsAssembler& dyn, const VectorXr& u, real_t dt, real_t theta, const solver::SolverBase& solver, const std::optional<solver::StepResidual>& residual,
                    real_t solve_seconds) override;

    // Steps of the kept files, in step order.
    std::vector<std::int64_t> keptSteps() const;

   private:
    struct Kept {
        std::int64_t step{-1};
        int iterations{0};
        std::string file;
        std::string manifest_row;
    };
    void writeManifest() const;

    const config::Config& m_cfg;
    std::int64_t m_step{-1};  // step being solved
    real_t m_time{0};         // t at the start of the step
    WarmStart m_warm_start;
    std::vector<Kept> m_kept;
};

}  // namespace cardillo::io::ffclib_export
