#include "_TSPMMSI.h"
#include <cstdio>

TSP_MMSI::Model model(bool magnetic) {
    TSP_MMSI::Model m;m.Fields=magnetic?3:1;
    m.vertices={{1,0,0},{0,1,0},{-1,0,0},{0,-1,0},{0,0,1},{0,0,-1}};
    m.faces={{4,0,1},{4,1,2},{4,2,3},{4,3,0},{5,1,0},{5,2,1},{5,3,2},{5,0,3}};
    m.data.resize(6*(2+m.Fields));
    for(int i=0;i<6;++i)m.SetState(i,{1,2,{1,.3,-.2}});
    return m;
}
void checkBlock(bool magnetic) {
    using namespace TSP_MMSI;
    Options settings;
    settings.AbsoluteTolerance = settings.RelativeTolerance = 1e-16;
    const std::vector<Observation> points{{0, 0, 8}, {0, 0, 8.125}};
    auto field = [&](double sign) {
        auto m = model(magnetic);
        for (std::size_t i = 0; i < m.vertices.size(); ++i)
            m.SetState(i, {1, 2, {1 + sign * .25 * m.vertices[i][0], 0, 0}});
        FastShellIntegrator engine(std::move(m), settings, 1);
        auto result = engine.LocalBlock(points, 2, Method::P1);
        for (const auto& site : result) {
            const auto& d = site.diagnostic;
            if (d.NearApproximation || d.QuadratureConverged || d.LimitReached || !std::isnan(d.ErrorRatio) ||
                !d.NearNodes || d.KernelNodes <= d.NearNodes)
                throw std::runtime_error("invalid P1 diagnostics");
        }
        try {
            engine.LocalBlock({{0, 0, 1.5}}, 1, Method::P1);
        } catch (const std::domain_error&) {
            return result;
        }
        throw std::runtime_error("interior P1 evaluation accepted");
    };
    const auto plus = field(1), minus = field(-1);
    const dd_real mass = dd_real::_pi * 28 / 3;
    double peak = 0;
    for (std::size_t i = 0; i < points.size(); ++i) {
        const dd_real r = points[i].radius, u = mass / r, a = u / r, b = a / r, c = b / r;
        const std::array<dd_real, 20> g{u, 0, 0,     -a, -b, 0, -b,    0, 0, 2 * b,
                                        0, 0, 3 * c, 0,  0,  0, 3 * c, 0, 0, -6 * c};
        const std::array<dd_real, 10> m{-a, 0, 0, 2 * b, 3 * c, 0, 3 * c, 0, 0, -6 * c};
        for (int k = 0; k < (magnetic ? 10 : 20); ++k) {
            const dd_real mean = (dd_real(plus[i].values[k]) + minus[i].values[k]) * .5;
            const auto error = abs(mean - (magnetic ? m[k] : g[k]));
            const int d = detail::Degree(k) + int(magnetic);
            const auto target = dd_real(settings.AbsoluteTolerance) / (magnetic ? 3 : 1) +
                                settings.RelativeTolerance * mass / pow(r, d + 1);
            peak = std::max(peak, to_double(error / target));
        }
    }
    std::printf("P1 complementary shell sources, magnetic=%d maximum error ratio %.9g\n", int(magnetic), peak);
    if (peak > 1) throw std::runtime_error("P1 shell symmetry error");
}
void checkShellCoordinates() {
    using namespace TSP_MMSI;
    auto m = model(false);
    for (std::size_t i = 0; i < m.vertices.size(); ++i)
        m.SetState(i, {6341000, 6371000, {2670, 0, 0}});
    Options options;
    options.AbsoluteTolerance = options.RelativeTolerance = 1e-16;
    options.DerivativeOrder = 3;
    FastShellIntegrator shell(std::move(m), options, 1);
    const Observation site{-4, -164, 6370999};
    const auto result = shell.LocalBlock({site}, 1, Method::Classic).front();
    const dd_real a = 6341000, r = site.radius, c = 4 * dd_real::_pi * 2670 / 3;
    const dd_real vz = -c * (r - a) * (r * r + r * a + a * a) / (r * r);
    const dd_real vzz = -c * (1 + 2 * a * a * a / (r * r * r));
    const dd_real vzzz = 6 * c * a * a * a / (r * r * r * r);
    if (!result.diagnostic.QuadratureConverged)
        throw std::runtime_error("shell quadrature did not converge");
    auto check = [&](int k, const dd_real& reference) {
        const auto error = abs((dd_real(result.values[k]) - reference) / reference);
        if (!(error <= options.RelativeTolerance))
            throw std::runtime_error("shell coordinate precision lost");
    };
    check(3, vz);
    check(9, vzz);
    check(12, -vzzz / 2);
    check(16, -vzzz / 2);
    check(19, vzzz);
}
int main() {
    try {
        checkShellCoordinates();
        const double latitude[]{31,-22},longitude[]{42,71},radius[]{3,1.5};
        for(bool magnetic:{false,true}){
            checkBlock(magnetic);
            TSP_MMSI::Options options;options.AbsoluteTolerance=options.RelativeTolerance=1e-16;
            options.DerivativeOrder=magnetic?2:1;
            const int fields=magnetic?10:20;const std::uint32_t mask=magnetic?14u:8u;
            std::array<std::array<double,2>,20>reference{},selected{};
            std::array<double*,20>all{},out{};
            for(int k=0;k<fields;++k){all[k]=reference[k].data();selected[k].fill(-123);
                if(mask>>k&1u)out[k]=selected[k].data();}
            TSP_MMSI::work_detail::Run(model(magnetic),2,latitude,longitude,radius,all,options,0);
            TSP_MMSI::work_detail::Run(model(magnetic),2,latitude,longitude,radius,out,options,0,mask);
            for(int k=0;k<fields;++k)for(int i=0;i<2;++i)
                if(selected[k][i]!=(mask>>k&1u?reference[k][i]:-123))
                    throw std::runtime_error("selected output mismatch or unrequested output overwritten");
            bool rejected=false;
            try{TSP_MMSI::work_detail::Run(model(magnetic),2,latitude,longitude,radius,out,options,0,0);}
            catch(const std::invalid_argument&){rejected=true;}
            if(!rejected)throw std::runtime_error("empty selection accepted for nonempty observations");
            std::array<double*,20>empty{};
            TSP_MMSI::work_detail::Run(model(magnetic),0,nullptr,nullptr,nullptr,empty,options,0,mask);
        }
        std::puts("PASS selected output, legacy default, null unused pointers, empty input, invalid selection");return 0;
    }catch(const std::exception&e){std::fprintf(stderr,"FAIL %s\n",e.what());return 1;}
}
