#pragma once

#include <entt/entt.hpp>
#include <fstream>
#include <iomanip>
#include <limits>
#include <string>
#include <vector>
#include "../config/config.hpp"
#include "../misc/types.hpp"
#include "../physics/body_kinematics.hpp"
#include "../physics/ecs_types.hpp"

namespace cardillo {
namespace io {

class CsvWriter {
   public:
    CsvWriter() = default;
    CsvWriter(const std::string& path, const std::vector<std::string>& header) { open(path, header); }

    // Construct with config: store pending path for lazy opening using config values
    CsvWriter(const config::Config& cfg, const std::string& suffix = "_tracked.csv") { m_pending_path = cfg.output_folder + "/" + cfg.outputPrefix() + suffix; }

    bool isOpen() const { return static_cast<bool>(m_stream); }

    void open(const std::string& path, const std::vector<std::string>& header) {
        // Request a larger internal buffer before opening (must be set before any I/O occurs) so
        // the once-per-timestep row writes below coalesce into far fewer underlying write() calls
        // over a long simulation run. Null buffer pointer: the streambuf owns/manages the memory
        // itself, so there's no external-lifetime concern.
        m_stream.rdbuf()->pubsetbuf(nullptr, 1 << 16);
        m_stream.open(path);
        if (!m_stream) return;
        m_stream << std::setprecision(std::numeric_limits<real_t>::max_digits10);
        for (size_t i = 0; i < header.size(); ++i) {
            m_stream << header[i];
            if (i + 1 < header.size()) m_stream << ",";
        }
        m_stream << "\n";
    }

    template <typename... Args>
    void writeRow(const Args&... args) {
        writeRowImpl(args...);
    }

    // Public API for pipeline-level writer: write tracked state (opens lazily)
    void writeTrackedState(real_t t, const entt::registry& reg) {
        if (!hasTracked(reg)) return;
        if (!isOpen() && !m_pending_path.empty()) {
            open(m_pending_path, trackedHeader());
        }
        if (!isOpen()) return;
        writeEntities(t, reg);
    }

   private:
    static bool hasTracked(const entt::registry& reg) {
        const auto view = reg.view<C_TrackTag>();
        return view.begin() != view.end();
    }

    // Position and linear velocity in the inertial basis, angular velocity in the body basis, orientation as
    // XYZ Euler angles; point masses have identity orientation and zero angular velocity.
    static std::vector<std::string> trackedHeader() {
        return std::vector<std::string>{"t", "name", "px", "py", "pz", "vx", "vy", "vz", "wx_body", "wy_body", "wz_body", "euler_x", "euler_y", "euler_z"};
    }

    void writeEntities(real_t t, const entt::registry& reg) {
        auto view = reg.view<C_TrackTag, C_Position3>();
        for (auto e : view) {
            const auto& tag = view.get<C_TrackTag>(e);
            const physics::BodyState state = physics::readBodyState(reg, e);
            const Vector3r& I_r_OC = state.position();
            const Vector3r I_v_C = state.linearVelocity(physics::Basis::Inertial);
            const Vector3r B_omega_IB = state.angularVelocity(physics::Basis::Body);
            const auto euler = state.transformationMatrix().canonicalEulerAngles(0, 1, 2);
            writeRow(t, tag.name, I_r_OC.x(), I_r_OC.y(), I_r_OC.z(), I_v_C.x(), I_v_C.y(), I_v_C.z(), B_omega_IB.x(), B_omega_IB.y(), B_omega_IB.z(), euler.x(), euler.y(), euler.z());
        }
    }

    void writeRowImpl() { m_stream << "\n"; }

    template <typename T, typename... Rest>
    void writeRowImpl(const T& value, const Rest&... rest) {
        m_stream << value;
        if constexpr (sizeof...(Rest) > 0) {
            m_stream << ",";
            writeRowImpl(rest...);
        } else {
            m_stream << "\n";
        }
    }

    std::ofstream m_stream;
    std::string m_pending_path;
};

}  // namespace io
}  // namespace cardillo
