#include "vtk_writer.hpp"
#include "../collision/collision_coal.hpp"
#include "../physics/assembly/dynamics_assembler.hpp"
#include "../physics/constraints/constraints.hpp"
#include "../physics/body_kinematics.hpp"
#include "mesh_generator.hpp"

#include <vtkCellArray.h>
#include <vtkFloatArray.h>
#include <vtkIntArray.h>
#include <vtkNew.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkPolyData.h>
#include <vtkXMLPolyDataWriter.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <sstream>
#include <unordered_map>

namespace cardillo::io {

namespace {

static inline float f32(real_t v) {
    return static_cast<float>(v);
}

static inline std::uint32_t entityKey(entt::entity e) {
    return static_cast<std::uint32_t>(entt::to_integral(e));
}

static real_t triangleArea(const Vector3r& a, const Vector3r& b, const Vector3r& c) {
    return static_cast<real_t>(0.5) * ((b - a).cross(c - a)).norm();
}

vtkSmartPointer<vtkFloatArray> makeFloatArray(const char* name, int numComponents) {
    vtkSmartPointer<vtkFloatArray> arr = vtkSmartPointer<vtkFloatArray>::New();
    arr->SetName(name);
    arr->SetNumberOfComponents(numComponents);
    return arr;
}

vtkSmartPointer<vtkIntArray> makeIntArray(const char* name) {
    vtkSmartPointer<vtkIntArray> arr = vtkSmartPointer<vtkIntArray>::New();
    arr->SetName(name);
    arr->SetNumberOfComponents(1);
    return arr;
}

}  // namespace

VtkWriter::VtkWriter(const config::Config& cfg)
    : m_cfg(cfg),
      m_outputDir(cfg.output_folder),
      m_baseName(cfg.outputPrefix()),
      m_frequency(cfg.output_interval_steps),
      m_writeSprings(true),
      m_springsBase(cfg.outputPrefix() + std::string("_springs")),
      m_writeContactManifolds(cfg.output_write_contact_manifolds),
      m_contactManifoldsBase(cfg.outputPrefix() + std::string("_contact_manifolds")) {
    if (m_frequency < 1) m_frequency = 1;
    if (!m_outputDir.empty()) fs::create_directories(m_outputDir);
    m_worker = std::thread(&VtkWriter::workerLoop, this);
}

VtkWriter::~VtkWriter() {
    {
        std::unique_lock<std::mutex> lock(m_queueMutex);
        m_stop = true;
    }
    m_cvNotEmpty.notify_all();
    m_cvNotFull.notify_all();
    if (m_worker.joinable()) m_worker.join();
}

void VtkWriter::setOutputDir(const std::string& dir) {
    m_outputDir = dir;
    if (!m_outputDir.empty()) fs::create_directories(m_outputDir);
}

void VtkWriter::setBaseName(const std::string& name) {
    m_baseName = name;
}
void VtkWriter::setFrequency(int freq) {
    m_frequency = std::max(1, freq);
}

void VtkWriter::maybeWrite(int step, real_t time, const World& sys, collision::CollisionCoal* collision_mgr, misc::TimingManager* timings,
                           physics::DynamicsAssembler* dyn) {
    if (step % m_frequency == 0) write(step, time, sys, collision_mgr, timings, dyn);
}

void VtkWriter::write(int step, real_t time, const World& sys, collision::CollisionCoal* collision_mgr, misc::TimingManager* timings,
                      physics::DynamicsAssembler* dyn) {
    auto sc = timings->scope(misc::TimingManager::TimerId::OutputWrite);

    std::vector<collision::Contact> contacts;
    if (dyn) contacts = dyn->contacts();

    std::vector<EntityMesh> meshes;
    const auto& reg = sys.ecs();
    auto vis = reg.view<C_VisualObject>();
    for (auto e : vis) {
        EntityMesh mesh;
        if (MeshGenerator::buildEntityMesh(sys, static_cast<entt::entity>(e), mesh)) {
            meshes.push_back(std::move(mesh));
        }
    }

    enrichPressure(meshes, sys, contacts);


    const std::string path = buildPath(m_baseName + "_geo", step);
    enqueueFrame(meshesToPolyData(meshes), m_pvdGeo, pvdPath(m_baseName + "_geo"), path, fs::path(path).filename().string(), step, time);

    if (m_writeContactManifolds && collision_mgr) {
        std::vector<collision::ContactManifold> manifolds = collision_mgr->m_contactManifolds;
        enrichManifolds(manifolds, contacts, m_cfg.sim_dt);
        const std::string path = buildPath(m_contactManifoldsBase, step);
        enqueueFrame(contactManifoldsToPolyData(manifolds), m_pvdContactManifolds, pvdPath(m_contactManifoldsBase), path, fs::path(path).filename().string(), step, time);
    }

    if (m_writeSprings) {
        auto pd = springsToPolyData(sys);
        if (pd) {
            const std::string path = buildPath(m_springsBase, step);
            enqueueFrame(pd, m_pvdSprings, pvdPath(m_springsBase), path, fs::path(path).filename().string(), step, time);
        }
    }
}

void VtkWriter::enrichPressure(std::vector<EntityMesh>& meshes, const World& sys, const std::vector<collision::Contact>& contacts) const {
    const auto& reg = sys.ecs();
    const real_t invDt = (m_cfg.sim_dt > (real_t)0) ? ((real_t)1 / m_cfg.sim_dt) : (real_t)1;
    constexpr real_t kMinArea = (real_t)1e-12;

    std::unordered_map<std::uint32_t, real_t> compressiveForce;
    compressiveForce.reserve(contacts.size() * 2 + 1);

    for (const auto& c : contacts) {
        const real_t pn = std::max((real_t)0, c.last_impulse(0)) * invDt;
        if (pn <= (real_t)0) continue;
        compressiveForce[entityKey(c.entity1)] += pn;
        compressiveForce[entityKey(c.entity2)] += pn;
    }

    for (auto& m : meshes) {
        m.entityPressure = (real_t)0;
        if (m.vertices.empty()) continue;
        if (!reg.valid(m.entity)) continue;

        real_t area = (real_t)0;
        for (const auto& t : m.triangles) {
            const int i0 = t[0];
            const int i1 = t[1];
            const int i2 = t[2];
            if (i0 < 0 || i1 < 0 || i2 < 0) continue;
            if ((std::size_t)i0 >= m.vertices.size() || (std::size_t)i1 >= m.vertices.size() || (std::size_t)i2 >= m.vertices.size()) continue;
            area += triangleArea(m.vertices[(std::size_t)i0], m.vertices[(std::size_t)i1], m.vertices[(std::size_t)i2]);
        }

        if (area <= kMinArea) continue;

        const auto it = compressiveForce.find(entityKey(m.entity));
        if (it == compressiveForce.end()) continue;

        const real_t p = it->second / area;
        m.entityPressure = std::isfinite(p) ? p : (real_t)0;
    }
}

void VtkWriter::enrichManifolds(std::vector<collision::ContactManifold>& manifolds, const std::vector<collision::Contact>& contacts, real_t dt) const {
    // detectAll() runs before the solve step, so Contact::last_impulse there is still last
    // step's warmstart seed. `contacts` here is fetched after the solve (same as the existing
    // contacts stream), so match manifold points to their solved Contact by position instead --
    // Contact::I_r_OP is computed in makeContact() as the same (p1+p2)*0.5 mid-surface point that
    // coal::ContactPatch::getPoint() gives, so the match is exact (to floating-point noise).
    constexpr real_t kMatchDist2 = (real_t)1e-12;
    const real_t invDt = (dt > (real_t)0) ? ((real_t)1 / dt) : (real_t)1;

    for (auto& m : manifolds) {
        for (auto& pt : m.points) {
            for (const auto& c : contacts) {
                const bool samePair = (c.entity1 == m.entity1 && c.entity2 == m.entity2) || (c.entity1 == m.entity2 && c.entity2 == m.entity1);
                if (!samePair) continue;
                if ((c.I_r_OP - pt.I_r_OP).squaredNorm() <= kMatchDist2) {
                    pt.impulse = c.last_impulse;
                    break;
                }
            }
        }

        m.pressure = (real_t)0;
        if (m.points.size() < 3) continue;

        Vector3r areaVec = Vector3r::Zero();
        const std::size_t n = m.points.size();
        for (std::size_t i = 0; i < n; ++i) {
            areaVec += m.points[i].I_r_OP.cross(m.points[(i + 1) % n].I_r_OP);
        }
        const real_t area = (real_t)0.5 * std::abs(areaVec.dot(m.I_n));
        if (area <= (real_t)1e-12) continue;

        real_t pnSum = (real_t)0;
        for (const auto& pt : m.points) pnSum += std::max<real_t>((real_t)0, pt.impulse.x());
        const real_t p = pnSum * invDt / area;
        m.pressure = std::isfinite(p) ? p : (real_t)0;
    }
}

std::string VtkWriter::buildPath(const std::string& prefix, int step) const {
    std::ostringstream ss;
    ss << prefix << '_' << std::setw(4) << std::setfill('0') << step << ".vtp";
    const std::string filename = ss.str();
    return m_outputDir.empty() ? filename : (fs::path(m_outputDir) / filename).string();
}

std::string VtkWriter::pvdPath(const std::string& prefix) const {
    const std::string filename = prefix + ".pvd";
    return m_outputDir.empty() ? filename : (fs::path(m_outputDir) / filename).string();
}

vtkSmartPointer<vtkPolyData> VtkWriter::meshesToPolyData(const std::vector<EntityMesh>& meshes) const {
    vtkNew<vtkPoints> points;
    vtkNew<vtkCellArray> polys;

    auto velocity = makeFloatArray("velocity", 3);
    auto acceleration = makeFloatArray("acceleration", 3);
    auto angularVelocityBody = makeFloatArray("angular_velocity_body", 3);
    auto angularVelocityInertial = makeFloatArray("angular_velocity_inertial", 3);
    auto entityVelocity = makeFloatArray("entity_velocity", 3);
    auto entityId = makeIntArray("entity_id");
    auto beamLengthRatio = makeFloatArray("beam_length_ratio", 1);
    auto entityPressure = makeFloatArray("entity_pressure", 1);
    auto texCoords = makeFloatArray("tex", 2);

    std::size_t base = 0;
    for (const auto& m : meshes) {
        const bool usePV = m.perVertexVelocity.size() == m.vertices.size();
        const bool usePA = m.perVertexAcceleration.size() == m.vertices.size();
        const bool useUV = m.hasUV && m.uvs.size() == m.vertices.size();
        const Vector3r I_omega_IB = m.A_IB * m.B_omega_IB;
        const Vector3r I_psi_IB = m.A_IB * m.B_psi_IB;

        for (std::size_t i = 0; i < m.vertices.size(); ++i) {
            const Vector3r& p = m.vertices[i];
            points->InsertNextPoint(f32(p.x()), f32(p.y()), f32(p.z()));

            Vector3r v = Vector3r::Zero();
            if (usePV) {
                v = m.perVertexVelocity[i];
            } else if (m.hasKinematics) {
                const Vector3r I_r_CP = p - m.I_r_OC;
                v = m.I_v_C + I_omega_IB.cross(I_r_CP);
            }
            velocity->InsertNextTuple3(f32(v.x()), f32(v.y()), f32(v.z()));

            Vector3r a = Vector3r::Zero();
            if (usePA) {
                a = m.perVertexAcceleration[i];
            } else if (m.hasKinematics) {
                const Vector3r I_r_CP = p - m.I_r_OC;
                a = m.I_a_C + I_psi_IB.cross(I_r_CP) + I_omega_IB.cross(I_omega_IB.cross(I_r_CP));
            }
            acceleration->InsertNextTuple3(f32(a.x()), f32(a.y()), f32(a.z()));

            const Vector3r B_omega_IB = m.hasKinematics ? m.B_omega_IB : Vector3r::Zero();
            angularVelocityBody->InsertNextTuple3(f32(B_omega_IB.x()), f32(B_omega_IB.y()), f32(B_omega_IB.z()));
            angularVelocityInertial->InsertNextTuple3(f32(I_omega_IB.x()), f32(I_omega_IB.y()), f32(I_omega_IB.z()));

            const Vector3r ev = usePV ? m.perVertexVelocity[i] : (m.hasKinematics ? m.I_v_C : Vector3r::Zero());
            entityVelocity->InsertNextTuple3(f32(ev.x()), f32(ev.y()), f32(ev.z()));

            entityId->InsertNextValue(m.entityId);
            beamLengthRatio->InsertNextValue(f32(m.beamLengthRatio));
            entityPressure->InsertNextValue(f32(m.entityPressure));

            if (useUV) {
                texCoords->InsertNextTuple2(m.uvs[i].x(), m.uvs[i].y());
            } else {
                texCoords->InsertNextTuple2(0.0, 0.0);
            }
        }

        for (const auto& t : m.triangles) {
            if (t[0] < 0 || t[1] < 0 || t[2] < 0) continue;
            if ((std::size_t)t[0] >= m.vertices.size() || (std::size_t)t[1] >= m.vertices.size() || (std::size_t)t[2] >= m.vertices.size()) continue;
            vtkIdType tri[3] = {static_cast<vtkIdType>(base + (std::size_t)t[0]), static_cast<vtkIdType>(base + (std::size_t)t[1]), static_cast<vtkIdType>(base + (std::size_t)t[2])};
            polys->InsertNextCell(3, tri);
        }
        base += m.vertices.size();
    }

    vtkSmartPointer<vtkPolyData> pd = vtkSmartPointer<vtkPolyData>::New();
    pd->SetPoints(points);
    pd->SetPolys(polys);
    vtkPointData* pdData = pd->GetPointData();
    pdData->AddArray(velocity);
    pdData->AddArray(acceleration);
    pdData->AddArray(angularVelocityBody);
    pdData->AddArray(angularVelocityInertial);
    pdData->AddArray(entityVelocity);
    pdData->AddArray(entityId);
    pdData->AddArray(beamLengthRatio);
    pdData->AddArray(entityPressure);
    pdData->SetTCoords(texCoords);
    return pd;
}

vtkSmartPointer<vtkPolyData> VtkWriter::springsToPolyData(const World& sys) const {
    // Point fields: one point per constraint at its attachment point P2 with to1to2 = I_r_OP1 - I_r_OP2
    // (the vector to P1); for joints a second point at the joint origin J (= P2) with to1 = I_r_OP1 - I_r_OJ,
    // to2 = I_r_OP2 - I_r_OJ and the joint axes ex, ey, ez of body 1 (columns of A_IJ1).
    const auto& patterns = sys.constraintPatterns();
    std::vector<Vector3r> positions;
    positions.reserve(patterns.size());
    std::vector<Vector3r> to1to2;
    to1to2.reserve(patterns.size());

    std::vector<Vector3r> tr_jointPos;
    std::vector<Vector3r> tr_to1;
    std::vector<Vector3r> tr_to2;
    std::vector<Vector3r> tr_ex;
    std::vector<Vector3r> tr_ey;
    std::vector<Vector3r> tr_ez;

    for (const auto& uptr : patterns) {
        if (!uptr) continue;

        Vector3r I_r_OP1, I_r_OP2;
        if (uptr->getAttachPointsInertial(I_r_OP1, I_r_OP2)) {
            positions.push_back(I_r_OP2);
            to1to2.push_back(I_r_OP1 - I_r_OP2);
        }

        if (auto* tr = dynamic_cast<const physics::TranslationRotationConstraint*>(uptr.get())) {
            const Vector3r jointPos = I_r_OP2;

            const auto& reg = sys.ecs();
            const entt::entity e1 = tr->entity1();
            if (e1 == entt::null || !reg.all_of<C_Orientation>(e1)) continue;

            const physics::JointProperties& jp = tr->jointProperties();
            const Matrix33r A_IJ1 = physics::readPose(reg, e1).transformationMatrix() * jp.A_B1J;

            tr_jointPos.push_back(jointPos);
            tr_to1.push_back(I_r_OP1 - jointPos);
            tr_to2.push_back(I_r_OP2 - jointPos);
            tr_ex.push_back(A_IJ1.col(0));
            tr_ey.push_back(A_IJ1.col(1));
            tr_ez.push_back(A_IJ1.col(2));
        }
    }

    const std::size_t n = positions.size();
    const std::size_t n_tr = tr_jointPos.size();
    if (n == 0 && n_tr == 0) return nullptr;

    vtkNew<vtkPoints> points;
    vtkNew<vtkCellArray> verts;
    const std::size_t totalPoints = n + n_tr;
    for (const auto& p : positions) points->InsertNextPoint(f32(p.x()), f32(p.y()), f32(p.z()));
    for (const auto& p : tr_jointPos) points->InsertNextPoint(f32(p.x()), f32(p.y()), f32(p.z()));
    for (std::size_t i = 0; i < totalPoints; ++i) {
        vtkIdType idx = static_cast<vtkIdType>(i);
        verts->InsertNextCell(1, &idx);
    }

    auto to1to2Arr = makeFloatArray("to1to2", 3);
    for (const auto& v : to1to2) to1to2Arr->InsertNextTuple3(f32(v.x()), f32(v.y()), f32(v.z()));
    for (std::size_t i = 0; i < n_tr; ++i) to1to2Arr->InsertNextTuple3(0.f, 0.f, 0.f);

    vtkSmartPointer<vtkFloatArray> to1Arr, to2Arr, exArr, eyArr, ezArr;
    if (n_tr > 0) {
        const auto fillTrField = [&](const char* name, const std::vector<Vector3r>& tail) {
            auto arr = makeFloatArray(name, 3);
            for (std::size_t i = 0; i < n; ++i) arr->InsertNextTuple3(0.f, 0.f, 0.f);
            for (const auto& v : tail) arr->InsertNextTuple3(f32(v.x()), f32(v.y()), f32(v.z()));
            return arr;
        };
        to1Arr = fillTrField("to1", tr_to1);
        to2Arr = fillTrField("to2", tr_to2);
        exArr = fillTrField("ex", tr_ex);
        eyArr = fillTrField("ey", tr_ey);
        ezArr = fillTrField("ez", tr_ez);
    }

    vtkSmartPointer<vtkPolyData> pd = vtkSmartPointer<vtkPolyData>::New();
    pd->SetPoints(points);
    pd->SetVerts(verts);
    vtkPointData* pdData = pd->GetPointData();
    pdData->AddArray(to1to2Arr);
    if (n_tr > 0) {
        pdData->AddArray(to1Arr);
        pdData->AddArray(to2Arr);
        pdData->AddArray(exArr);
        pdData->AddArray(eyArr);
        pdData->AddArray(ezArr);
    }
    return pd;
}

vtkSmartPointer<vtkPolyData> VtkWriter::contactManifoldsToPolyData(const std::vector<collision::ContactManifold>& manifolds) const {
    vtkNew<vtkPoints> points;
    vtkNew<vtkCellArray> verts;
    vtkNew<vtkCellArray> lines;
    vtkNew<vtkCellArray> polys;

    auto normalArr = makeFloatArray("normal", 3);
    auto tangent1Arr = makeFloatArray("tangent1", 3);
    auto tangent2Arr = makeFloatArray("tangent2", 3);
    auto penetrationArr = makeFloatArray("penetration", 1);
    auto pressureArr = makeFloatArray("pressure", 1);
    auto frictionMuArr = makeFloatArray("friction_mu", 1);
    auto id1Arr = makeIntArray("id_1");
    auto id2Arr = makeIntArray("id_2");
    auto patchIdArr = makeIntArray("patch_id");
    // Percussion (impulse over the step) acting on body 2 (id_2) at each contact point:
    // pn * I_n + pt1 * I_t1 + pt2 * I_t2, normal from body 1 to body 2 (see Contact::last_impulse).
    auto pnArr = makeFloatArray("pn", 1);
    auto pt1Arr = makeFloatArray("pt1", 1);
    auto pt2Arr = makeFloatArray("pt2", 1);
    auto ptMagArr = makeFloatArray("pt_mag", 1);
    auto percussionNormalArr = makeFloatArray("percussion_normal", 3);
    auto percussionTangentArr = makeFloatArray("percussion_tangent", 3);
    auto percussionArr = makeFloatArray("percussion", 3);

    vtkIdType base = 0;
    for (std::size_t im = 0; im < manifolds.size(); ++im) {
        const auto& m = manifolds[im];
        const std::size_t n = m.points.size();
        if (n == 0) continue;

        for (const auto& pt : m.points) {
            points->InsertNextPoint(f32(pt.I_r_OP.x()), f32(pt.I_r_OP.y()), f32(pt.I_r_OP.z()));

            normalArr->InsertNextTuple3(f32(m.I_n.x()), f32(m.I_n.y()), f32(m.I_n.z()));
            tangent1Arr->InsertNextTuple3(f32(m.I_t1.x()), f32(m.I_t1.y()), f32(m.I_t1.z()));
            tangent2Arr->InsertNextTuple3(f32(m.I_t2.x()), f32(m.I_t2.y()), f32(m.I_t2.z()));
            penetrationArr->InsertNextValue(f32(m.penetration));
            pressureArr->InsertNextValue(f32(m.pressure));
            frictionMuArr->InsertNextValue(f32(m.friction_mu));
            id1Arr->InsertNextValue((int)entt::to_integral(m.entity1));
            id2Arr->InsertNextValue((int)entt::to_integral(m.entity2));
            patchIdArr->InsertNextValue((int)im);

            const real_t pn = std::max<real_t>((real_t)0, pt.impulse.x());
            const real_t pt1 = pt.impulse.y();
            const real_t pt2 = pt.impulse.z();
            pnArr->InsertNextValue(f32(pn));
            pt1Arr->InsertNextValue(f32(pt1));
            pt2Arr->InsertNextValue(f32(pt2));
            ptMagArr->InsertNextValue(static_cast<float>(std::sqrt((double)pt1 * pt1 + (double)pt2 * pt2)));
            const Vector3r pN = pn * m.I_n;
            const Vector3r pT = pt1 * m.I_t1 + pt2 * m.I_t2;
            const Vector3r pvec = pN + pT;
            percussionNormalArr->InsertNextTuple3(f32(pN.x()), f32(pN.y()), f32(pN.z()));
            percussionTangentArr->InsertNextTuple3(f32(pT.x()), f32(pT.y()), f32(pT.z()));
            percussionArr->InsertNextTuple3(f32(pvec.x()), f32(pvec.y()), f32(pvec.z()));
        }

        if (n == 1) {
            vtkIdType idx = base;
            verts->InsertNextCell(1, &idx);
        } else if (n == 2) {
            vtkIdType ids[2] = {base, base + 1};
            lines->InsertNextCell(2, ids);
        } else {
            std::vector<vtkIdType> ids(n);
            for (std::size_t i = 0; i < n; ++i) ids[i] = base + static_cast<vtkIdType>(i);
            polys->InsertNextCell(static_cast<vtkIdType>(n), ids.data());
        }
        base += static_cast<vtkIdType>(n);
    }

    vtkSmartPointer<vtkPolyData> pd = vtkSmartPointer<vtkPolyData>::New();
    pd->SetPoints(points);
    pd->SetVerts(verts);
    pd->SetLines(lines);
    pd->SetPolys(polys);
    vtkPointData* pdData = pd->GetPointData();
    pdData->AddArray(normalArr);
    pdData->AddArray(tangent1Arr);
    pdData->AddArray(tangent2Arr);
    pdData->AddArray(penetrationArr);
    pdData->AddArray(pressureArr);
    pdData->AddArray(frictionMuArr);
    pdData->AddArray(id1Arr);
    pdData->AddArray(id2Arr);
    pdData->AddArray(patchIdArr);
    pdData->AddArray(pnArr);
    pdData->AddArray(pt1Arr);
    pdData->AddArray(pt2Arr);
    pdData->AddArray(ptMagArr);
    pdData->AddArray(percussionNormalArr);
    pdData->AddArray(percussionTangentArr);
    pdData->AddArray(percussionArr);
    return pd;
}

void VtkWriter::writeVtp(const vtkSmartPointer<vtkPolyData>& pd, const std::string& path) {
    if (!pd) return;
    vtkNew<vtkXMLPolyDataWriter> writer;
    writer->SetFileName(path.c_str());
    writer->SetInputData(pd);
    writer->SetDataModeToBinary();
    writer->SetCompressorTypeToNone();
    writer->Write();
}

void VtkWriter::enqueueFrame(vtkSmartPointer<vtkPolyData> pd, PvdWriter& pvd, const std::string& pvdFilePath, const std::string& vtpPath, const std::string& vtpBaseName, int step,
                            real_t time) {
    if (!pd) return;
    std::unique_lock<std::mutex> lock(m_queueMutex);
    m_cvNotFull.wait(lock, [this] { return m_queue.size() < kMaxQueueDepth || m_stop; });
    if (m_stop) return;
    m_queue.push_back([pd = std::move(pd), &pvd, pvdFilePath, vtpPath, vtpBaseName, step, time]() {
        writeVtp(pd, vtpPath);
        pvd.addEntry(step, time, vtpBaseName);
        pvd.write(pvdFilePath);
    });
    lock.unlock();
    m_cvNotEmpty.notify_one();
}

void VtkWriter::workerLoop() {
    while (true) {
        std::function<void()> job;
        {
            std::unique_lock<std::mutex> lock(m_queueMutex);
            m_cvNotEmpty.wait(lock, [this] { return !m_queue.empty() || m_stop; });
            if (m_queue.empty()) {
                if (m_stop) return;
                continue;
            }
            job = std::move(m_queue.front());
            m_queue.pop_front();
        }
        m_cvNotFull.notify_one();
        job();
    }
}

}  // namespace cardillo::io
