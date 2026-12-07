#include <cfloat>
#include <InclusionMicrostructure/InclusionStressEvaluator.h>
#include <InclusionMicrostructure/SphericalInclusion.h>
#include <InclusionMicrostructure/EllipsoidalInclusion.h>
#include <InclusionMicrostructure/PolyhedronInclusion.h>
#include <DislocationDynamics/StraightDislocationSegmentMoments.h>
#include <FMM/BoxBoundaryTolerance.h>
#include <atomic>
#include <set>
#include <limits>
#include <mutex>
#include <exception>
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
#include <FMM/InclusionStressKernelFamily.h>
#include <FMM/PeriodicInclusionKernel.h>
#include <FMM/KokkosFMMInteraction.h>
#endif
namespace model
{
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
namespace
{
    constexpr double inclusionSeparationFactor=2.0;
    using Vector=Eigen::Vector3d;
    using Matrix=Eigen::Matrix3d;
    using Ex=Kokkos::DefaultExecutionSpace;
    using Interaction=KokkosFMMInteraction<InclusionStressKernelFamily>;
    using View=Interaction::View;
    using Positions=std::array<std::vector<double>,3>;
    struct Geometry
    {
        Vector center=Vector::Zero();
        Matrix axes=Matrix::Zero(),tau=Matrix::Zero();
        std::vector<std::array<Vector,4>> tetrahedra;
        std::vector<double> key;
        Vector lo,hi;
        int level=-1;
        std::size_t box=0;
    };
    void append(std::vector<double>& key,const Matrix& m)
    { for(int j=0;j<3;++j) { for(int i=0;i<3;++i) { key.push_back(m(i,j)); } } }
    void append(std::vector<double>& key,const Vector& x)
    { for(int i=0;i<3;++i) { key.push_back(x[i]); } }
    std::size_t leaf(const BoxTree<3>& tree,const Vector& x)
    {
        if(!tree.contains(x,boxBoundaryTolerance(tree.lower(),tree.upper())))
        { throw std::out_of_range("Inclusion stress target outside FMM root"); }
        const auto q=tree.fractional(x);const int n=1<<tree.depth();
        return std::clamp(int(q[0]*n),0,n-1)+n*(std::clamp(int(q[1]*n),0,n-1)+n*std::clamp(int(q[2]*n),0,n-1));
    }
    Geometry geometry(const EshelbyInclusionBase<3>& inclusion,const BoxTree<3>& tree)
    {
        Geometry g;g.key={inclusion.nu,inclusion.mu,inclusion.lambda,inclusion.eTNorm};
        append(g.key,inclusion.eT);append(g.key,inclusion.pT);
        g.tau=2*inclusion.mu*inclusion.eT+inclusion.lambda*inclusion.eT.trace()*Matrix::Identity();
        if(const auto* sphere=dynamic_cast<const SphericalInclusion<3>*>(&inclusion))
        {
            g.key.push_back(0);g.key.push_back(sphere->a);g.key.push_back(sphere->a2);
            if(!std::isfinite(sphere->a)||sphere->a<=0) { throw std::invalid_argument("Invalid inclusion FMM radius"); }
            g.center=sphere->C;g.axes=sphere->a*Matrix::Identity();g.tau=sphere->pT;
            if(sphere->eTNorm<=std::numeric_limits<float>::epsilon()) { g.tau.setZero(); }
        }
        else if(const auto* ellipsoid=dynamic_cast<const EllipsoidalInclusion<3>*>(&inclusion))
        { g.key.push_back(1);g.center=ellipsoid->C;g.axes=ellipsoid->axes; }
        else if(const auto* poly=dynamic_cast<const PolyhedronInclusion<3>*>(&inclusion))
        {
            g.key.push_back(2);
            std::map<std::size_t,Vector> vertices;
            for(const auto& face:poly->faces) { for(const auto& vertex:face.second) { vertices.emplace(vertex); } }
            if(vertices.size()<4) { throw std::invalid_argument("Inclusion FMM needs a nondegenerate convex polyhedron"); }
            for(const auto& vertex:vertices) { g.center+=vertex.second; }
            g.center/=double(vertices.size());g.lo=Vector::Constant(INFINITY);g.hi=-g.lo;
            double scale=0;for(const auto& vertex:vertices) { scale=std::max(scale,(vertex.second-g.center).norm()); }
            std::map<std::pair<std::size_t,std::size_t>,unsigned> edges;
            for(const auto& face:poly->faces)
            {
                if(face.second.size()<3) { throw std::invalid_argument("Degenerate inclusion face"); }
                for(std::size_t k=0;k<face.second.size();++k)
                { const auto a=face.second[k].first,b=face.second[(k+1)%face.second.size()].first;++edges[std::minmax(a,b)]; }
            }
            for(const auto& edge:edges) { if(edge.second!=2) { throw std::invalid_argument("Inclusion FMM requires a closed polyhedron"); } }
            for(const auto& plane:poly->planes()) { for(const auto& vertex:vertices)
            {
                if(plane.second.signedDistanceTo(vertex.second)>1.e-10*std::max(scale,1.0))
                { throw std::invalid_argument("Inclusion FMM requires a convex, outward-oriented polyhedron"); }
            } }
            for(const auto& face:poly->faces)
            {
                g.key.push_back(double(face.second.size()));
                for(const auto& vertex:face.second)
                {
                    append(g.key,vertex.second);
                    const auto q=tree.fractional(vertex.second);g.lo=g.lo.cwiseMin(q);g.hi=g.hi.cwiseMax(q);
                }
                for(std::size_t k=1;k+1<face.second.size();++k)
                { g.tetrahedra.push_back({g.center,face.second[0].second,face.second[k].second,face.second[k+1].second}); }
            }
            if(poly->eTNorm<=std::numeric_limits<float>::epsilon()) { g.tau.setZero(); }
        }
        else { throw std::invalid_argument("Inclusion shape has no FMM volume moments"); }
        append(g.key,g.center);append(g.key,g.axes);
        if(g.tetrahedra.empty())
        {
            if(!g.axes.allFinite()||g.axes.determinant()==0) { throw std::invalid_argument("Invalid inclusion FMM axes"); }
            const Matrix map=tree.inverseBasis()*g.axes;
            Vector extent;for(int c=0;c<3;++c) { extent[c]=map.row(c).norm(); }
            const Vector q=tree.fractional(g.center);g.lo=q-extent;g.hi=q+extent;
        }
        if(!g.lo.allFinite()||!g.hi.allFinite()||!g.tau.allFinite()) { throw std::invalid_argument("Nonfinite inclusion FMM source"); }
        // Protruding shapes cannot enter ordinary M2L; compact M2L locals can still represent them.
        for(unsigned level=0;level<=tree.depth();++level)
        {
            const int n=1<<level;Eigen::Vector3i cell;bool fits=true;
            for(int c=0;c<3;++c)
            {
                cell[c]=std::clamp(int(std::floor(g.lo[c]*n)),0,n-1);
                const double eps=64*std::numeric_limits<double>::epsilon();
                fits=fits && g.lo[c]>=double(cell[c])/n-eps && g.hi[c]<=double(cell[c]+1)/n+eps;
            }
            if(!fits) { break; }
            g.level=int(level);g.box=cell[0]+n*(cell[1]+n*cell[2]);
        }
        return g;
    }
    void weights(int p,const Vector& coordinate,double w[3][6])
    {
        for(int c=0;c<3;++c) { for(int j=0;j<p;++j)
        {
            const double a=std::cos(std::numbers::pi*j/(p-1));w[c][j]=1;
            for(int k=0;k<p;++k) { if(k!=j)
            { const double b=std::cos(std::numbers::pi*k/(p-1));w[c][j]*=(coordinate[c]-b)/(a-b); } }
        } }
    }
    Eigen::VectorXd moments(const Geometry& g,const Vector& center,const Matrix& inverseMap,int p)
    {
        const int degree=3*(p-1),P=p*p*p;
        Eigen::VectorXd result=Eigen::VectorXd::Zero(P);
        const auto add=[&](const Vector& x,double weight)
        {
            double w[3][6];weights(p,inverseMap*(x-center),w);
            for(int j=0;j<P;++j) { result[j]+=weight*w[0][j%p]*w[1][(j/p)%p]*w[2][j/(p*p)]; }
        };
        // Integrate the polynomial basis, not the singular stress kernel.
        // Duffy Jacobians raise the maximum per-coordinate degree by two.
        const SegmentGaussRule radial((degree+4)/2);
        if(g.tetrahedra.empty())
        {
            const SegmentGaussRule polar((degree+2)/2);const int azimuth=2*degree+2;
            for(std::size_t i=0;i<radial.x.size();++i)
            {
                const double rho=(radial.x[i]+1)/2;
                for(std::size_t j=0;j<polar.x.size();++j)
                {
                    const double z=polar.x[j],t=std::sqrt(std::max(0.,1-z*z));
                    for(int k=0;k<azimuth;++k)
                    {
                        const double phi=2*std::numbers::pi*k/azimuth;
                        add(g.center+g.axes*(rho*Vector(t*std::cos(phi),t*std::sin(phi),z)),
                            std::abs(g.axes.determinant())*rho*rho*radial.w[i]*.5*polar.w[j]*2*std::numbers::pi/azimuth);
                    }
                }
            }
        }
        else
        {
            for(const auto& t:g.tetrahedra)
            {
                Matrix B;for(int c=0;c<3;++c) { B.col(c)=t[c+1]-t[0]; }
                const double det=std::abs(B.determinant());
                for(std::size_t i=0;i<radial.x.size();++i) { for(std::size_t j=0;j<radial.x.size();++j) { for(std::size_t k=0;k<radial.x.size();++k)
                {
                    const double u=(radial.x[i]+1)/2,v=(radial.x[j]+1)/2,w=(radial.x[k]+1)/2;
                    add(t[0]+B*Vector(u,(1-u)*v,(1-u)*(1-v)*w),det*(1-u)*(1-u)*(1-v)*radial.w[i]*radial.w[j]*radial.w[k]/8);
                } } }
            }
        }
        return result;
    }
    struct Registrations
    {
        std::shared_ptr<FMMManager> manager;std::string prefix;std::vector<std::string> kernels,interactions;
        explicit Registrations(std::shared_ptr<FMMManager> m):manager(std::move(m))
        {
            static std::atomic<std::size_t> serial{0};prefix="inclusions/"+std::to_string(serial.fetch_add(1))+"/";
            if(!manager||!Kokkos::is_initialized()||Kokkos::is_finalized()) { throw std::logic_error("Inclusion FMM requires initialized shared runtime"); }
        }
        ~Registrations()
        {
            for(const auto& n:interactions) { manager->unregisterInteraction(n); }
            for(const auto& n:kernels) { manager->unregisterKernel(n); }
        }
    };
}
struct InclusionStressEvaluator::Impl
{
    Registrations registrations;
    std::shared_ptr<const BoxTree<3>> tree;
    std::uint64_t revision;
    Sources sources;std::vector<Geometry> geometry_;std::vector<int> levels;std::vector<std::size_t> direct;
    std::map<std::size_t,Vector> targets;
    Eigen::MatrixXd lattice,latticeInverse;
    std::vector<Vector> imageShifts{Vector::Zero()};
    std::vector<double> periodicLocals;
    Vector canonical(const Vector& x) const
    {
        if(lattice.cols()==0) { return x; }
        const Eigen::VectorXd q=latticeInverse*(x-tree->physical(Vector::Zero()));
        return x-lattice*q.array().floor().matrix();
    }
    struct ImageSource { std::size_t source,image; };

    int order;std::size_t budget,builds=0;bool svd;double svdTolerance;
    struct Channel
    {
        std::shared_ptr<const BoxTree<3>> tree;
        std::vector<std::vector<std::size_t>> bins;
        std::unique_ptr<ShiftedBoxNeighbors> neighbors;
        Positions markers;View coefficients;
        std::shared_ptr<Interaction> interaction;
        std::vector<double> locals;
        std::set<std::size_t> targetLeaves;
        std::string kernelName,interactionName;
    };
    std::vector<Channel> channels;
    using Translation=Eigen::Matrix<double,Eigen::Dynamic,6,Eigen::RowMajor>;
    using Key=std::array<double,4>; // Shape identity and physical target-minus-source displacement.
    struct CompactShape
    {
        Matrix basis;
        Eigen::VectorXd moments;
        std::vector<Vector> nodes;
        double radius,nu;
    };
    std::vector<CompactShape> compactShapes;
    std::vector<std::size_t> sourceShape;
    std::map<Key,std::shared_ptr<const Translation>> compactCache;
    std::size_t compactBytes=0;
    struct LeafData
    {
        std::vector<ImageSource> direct;
        std::vector<std::array<double,6>> locals;
        std::size_t compactSources=0;
    };
    std::map<std::size_t,LeafData> extentLeaves;
    struct Pair { std::size_t source,translation; };
    std::shared_ptr<const Translation> translation(const Key& key) const
    {
        const auto& shape=compactShapes.at(std::size_t(key[0]));
        const int P=order*order*order,n=1<<tree->depth();
        auto value=std::make_shared<Translation>(6*P,6);value->setZero();
        const InclusionStressKernel kernel{shape.nu};
        const Vector displacement(key[1],key[2],key[3]);
        for(int a=0;a<P;++a)
        {
            const Vector q(std::cos(std::numbers::pi*(a%order)/(order-1)),
                std::cos(std::numbers::pi*((a/order)%order)/(order-1)),
                std::cos(std::numbers::pi*(a/(order*order))/(order-1)));
            const Vector target=displacement+tree->basis()*q/(2*n);
            for(int b=0;b<P;++b)
            {
                const Vector r=target-shape.nodes[b];double data[4];
                if(r.squaredNorm()==0) { throw std::logic_error("Overlapping compact M2L interpolation nodes"); }
                kernel.prepareTranslation(r.data(),data);
                for(int c=0;c<6;++c)
                {
                    double unit[6]={},out[6]={};unit[c]=shape.moments[b];kernel.applyTranslation(data,unit,out);
                    for(int k=0;k<6;++k) { (*value)(6*a+k,c)+=out[k]; }
                }
            }
        }
        if(!value->allFinite()) { throw std::runtime_error("Nonfinite compact inclusion translation"); }
        return value;
    }
    std::vector<LeafData> prepareCompactLeaves(const std::vector<std::pair<std::size_t,Vector>>& added)
    {
        std::vector<LeafData> prepared(added.size());
        std::vector<std::vector<Pair>> pairs(added.size());std::map<Key,std::size_t> lookup;
        std::vector<Key> keys;
        const double targetRadius=.5*tree->cellDiameter(tree->depth());
        const int P=order*order*order;
        for(std::size_t a=0;a<added.size();++a)
        {
            const auto& center=added[a].second;auto& result=prepared[a];
            // Only reclassify sources excluded from the existing safe hierarchical M2L lists.
            std::vector<ImageSource> candidates;
            for(auto i:direct) { for(std::size_t image=0;image<imageShifts.size();++image) { candidates.push_back({i,image}); } }
            for(const auto& ch:channels)
            {
                const auto b=leaf(*ch.tree,center);
                for(const auto& near:ch.neighbors->rows[b])
                { for(auto i:ch.bins[near.source]) { candidates.push_back({i,near.image}); } }
            }
            for(const auto& candidate:candidates)
            {
                const auto i=candidate.source;
                const auto type=sourceShape[i];const auto& shape=compactShapes[type];
                const Vector displacement=center-geometry_[i].center-imageShifts[candidate.image];
                // Bound the compact interpolation support, not just the physical material.
                if(displacement.norm()>2.02*(shape.radius+targetRadius))
                {
                    const Key key{double(type),displacement[0],displacement[1],displacement[2]};
                    const auto [it,inserted]=lookup.emplace(key,keys.size());
                    if(inserted) { keys.push_back(key); }
                    pairs[a].push_back({i,it->second});
                }
                else { result.direct.push_back(candidate); }
            }
            result.compactSources=pairs[a].size();
            if(!pairs[a].empty()) { result.locals.resize(P); }
        }
        // Bound temporary operator storage independently of the persistent cache budget.
        const std::size_t bytes=std::size_t(6*P)*6*sizeof(double);
        const std::size_t batch=std::max(std::size_t(1),(32u*1024u*1024u)/bytes);
        for(std::size_t begin=0;begin<keys.size();begin+=batch)
        {
            const auto end=std::min(keys.size(),begin+batch);
            std::vector<std::shared_ptr<const Translation>> operators(end-begin);
            std::exception_ptr failure;std::mutex failureMutex;
            for(std::size_t j=begin;j<end;++j)
            { const auto it=compactCache.find(keys[j]);if(it!=compactCache.end()) { operators[j-begin]=it->second; } }
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
            for(std::size_t j=begin;j<end;++j)
            {
                try { if(!operators[j-begin]) { operators[j-begin]=translation(keys[j]); } }
                catch(...) { std::lock_guard<std::mutex> lock(failureMutex);if(!failure) { failure=std::current_exception(); } }
            }
            if(failure) { std::rethrow_exception(failure); }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
            for(std::size_t a=0;a<added.size();++a)
            {
                // Parallel over targets: deterministic source order, no atomic tensor accumulation.
                for(const auto& pair:pairs[a])
                {
                    if(pair.translation<begin||pair.translation>=end) { continue; }
                    const auto& tau=geometry_[pair.source].tau;
                    Eigen::Matrix<double,6,1> q;q<<tau(0,0),tau(0,1),tau(0,2),tau(1,1),tau(1,2),tau(2,2);
                    const auto& op=*operators[pair.translation-begin];
                    for(int j=0;j<P;++j)
                    {
                        const Eigen::Matrix<double,6,1> value=op.template middleRows<6>(6*j)*q;
                        for(int c=0;c<6;++c) { prepared[a].locals[j][c]+=value[c]; }
                    }
                }
            }
            for(std::size_t j=begin;j<end;++j)
            {
                if(!compactCache.count(keys[j]) && bytes<=budget-compactBytes)
                { compactCache.emplace(keys[j],operators[j-begin]);compactBytes+=bytes; }
            }
        }
        return prepared;
    }
    Impl(std::shared_ptr<FMMManager> m,std::shared_ptr<const BoxTree<3>> t,const Sources& src,int p,std::size_t bytes,bool compress,double tolerance,const Eigen::MatrixXd& periodic)
        :registrations(std::move(m)),tree(std::move(t)),revision(tree?tree->revision():0),sources(src),order(p),budget(bytes),svd(compress),svdTolerance(tolerance)
    {
        if(!tree||p<2||p>6) { throw std::invalid_argument("Invalid inclusion FMM tree/order"); }
        std::map<std::pair<int,double>,std::vector<std::size_t>> groups;
        for(std::size_t i=0;i<src.size();++i)
        {
            if(!src[i]) { throw std::invalid_argument("Null inclusion source"); }
            geometry_.push_back(geometry(*src[i],*tree));levels.push_back(geometry_.back().level);
            if(levels.back()>0) { groups[{levels.back(),src[i]->nu}].push_back(i); }
            else { direct.push_back(i); }
        }
        // Compact interpolation geometry is independent of enclosing tree-cell ownership.
        std::map<std::vector<double>,std::size_t> shapeLookup;
        for(const auto& g:geometry_)
        {
            Geometry normalized=g;normalized.center.setZero();
            for(auto& tetra:normalized.tetrahedra) { for(auto& vertex:tetra) { vertex-=g.center; } }
            Matrix basis=g.axes;
            if(!g.tetrahedra.empty())
            {
                Vector half=Vector::Zero();
                for(const auto& tetra:normalized.tetrahedra) { for(const auto& vertex:tetra) { half=half.cwiseMax(vertex.cwiseAbs()); } }
                basis=half.asDiagonal();
            }
            if(std::abs(basis.determinant())==0) { throw std::invalid_argument("Degenerate compact inclusion support"); }
            const auto values=moments(normalized,Vector::Zero(),basis.inverse(),p);
            std::vector<double> key{src[sourceShape.size()]->nu};append(key,basis);
            for(int j=0;j<values.size();++j) { key.push_back(values[j]); }
            const auto [it,inserted]=shapeLookup.emplace(key,compactShapes.size());sourceShape.push_back(it->second);
            if(inserted)
            {
                CompactShape shape;shape.basis=basis;shape.moments=values;shape.nu=key.front();shape.radius=0;
                for(int j=0;j<8;++j)
                { shape.radius=std::max(shape.radius,(basis*Vector(j&1?1:-1,j&2?1:-1,j&4?1:-1)).norm()); }
                for(int j=0;j<p*p*p;++j)
                { shape.nodes.push_back(basis*Vector(std::cos(std::numbers::pi*(j%p)/(p-1)),std::cos(std::numbers::pi*((j/p)%p)/(p-1)),std::cos(std::numbers::pi*(j/(p*p))/(p-1)))); }
                compactShapes.push_back(std::move(shape));
            }
        }
        lattice=periodic;
        if(lattice.cols())
        {
            // Validate geometry and material through the Ewald kernel before constructing images.
            PeriodicInclusionKernel validate(lattice,src.empty()?.3:src.front()->nu);
            latticeInverse=(lattice.transpose()*lattice).inverse()*lattice.transpose();
            Vector lo=Vector::Zero(),hi=Vector::Ones();
            for(const auto& g:geometry_) { lo=lo.cwiseMin(g.lo);hi=hi.cwiseMax(g.hi); }
            const Vector sourceCenter=tree->physical((lo+hi)/2),targetCenter=tree->physical(Vector::Constant(.5));
            const Matrix sourceBasis=tree->basis()*(hi-lo).asDiagonal();
            double sourceRadius=0;
            for(int j=0;j<8;++j) { sourceRadius=std::max(sourceRadius,(sourceBasis*Vector(j&1?.5:-.5,j&2?.5:-.5,j&4?.5:-.5)).norm()); }
            const double radius=2.02*(sourceRadius+.5*tree->cellDiameter(0)+(sourceCenter-targetCenter).norm());
            const int limit=int(std::ceil(radius/Eigen::JacobiSVD<Eigen::MatrixXd>(lattice).singularValues().minCoeff()));
            if(limit>32) { throw std::invalid_argument("Periodic inclusion neighborhood too large; reduce skew or source extent"); }
            imageShifts.clear();const int rank=lattice.cols();
            for(int z=rank==3?-limit:0;z<=(rank==3?limit:0);++z) { for(int y=rank>=2?-limit:0;y<=(rank>=2?limit:0);++y) { for(int x=-limit;x<=limit;++x)
            {
                Eigen::VectorXd index(rank);index[0]=x;if(rank>=2) { index[1]=y; }if(rank==3) { index[2]=z; }
                const Vector shift=lattice*index;if(shift.norm()<=radius) { imageShifts.push_back(shift); }
            } } }
            buildPeriodicLocals(sourceCenter,sourceBasis);
        }
        Ex ex;
        for(const auto& group:groups)
        {
            channels.emplace_back();auto& ch=channels.back();const int depth=group.first.first,n=1<<depth,P=p*p*p;
            ch.tree=std::make_shared<BoxTree<3>>(tree->physical(Vector::Zero()),tree->basis(),depth,BoxTree<3>::LatticeTag{});
            ch.bins.resize(std::size_t(n)*n*n);
            for(auto i:group.second) { ch.bins[geometry_[i].box].push_back(i); }
            ch.neighbors=std::make_unique<ShiftedBoxNeighbors>(*ch.tree,imageShifts,inclusionSeparationFactor);
            ch.coefficients=View("inclusion volume coefficients",ch.bins.size()*P,6);
            auto h=Kokkos::create_mirror(ch.coefficients);Kokkos::deep_copy(h,0.0);
            for(std::size_t b=0;b<ch.bins.size();++b)
            {
                if(ch.bins[b].empty()) { continue; }
                const Vector marker=ch.tree->cellCenter(depth,b);
                for(int c=0;c<3;++c) { ch.markers[c].push_back(marker[c]); }
                for(auto i:ch.bins[b])
                {
                    const auto values=moments(geometry_[i],tree->cellCenter(depth,geometry_[i].box),2*n*tree->inverseBasis(),p);const auto& tau=geometry_[i].tau;
                    const double q[6]={tau(0,0),tau(0,1),tau(0,2),tau(1,1),tau(1,2),tau(2,2)};
                    for(int j=0;j<P;++j) { for(int c=0;c<6;++c) { h(b*P+j,c)+=values[j]*q[c]; } }
                }
            }
            Kokkos::deep_copy(ex,ch.coefficients,h);
            ch.kernelName=registrations.prefix+std::to_string(channels.size());ch.interactionName=ch.kernelName+"/stress";
            registrations.manager->registerKernel(ch.kernelName,InclusionStressKernelFamily(group.first.second));
            registrations.kernels.push_back(ch.kernelName);registrations.interactions.push_back(ch.interactionName);
        }
        ex.fence();
    }
    void buildPeriodicLocals(const Vector& sourceCenter,const Matrix& sourceBasis)
    {
        const int P=order*order*order;periodicLocals.assign(6*P,0);
        const Vector targetCenter=tree->physical(Vector::Constant(.5));
        std::vector<Vector> sourceNodes(P),targetNodes(P);
        for(int j=0;j<P;++j)
        {
            const Vector q(std::cos(std::numbers::pi*(j%order)/(order-1)),std::cos(std::numbers::pi*((j/order)%order)/(order-1)),std::cos(std::numbers::pi*(j/(order*order))/(order-1)));
            sourceNodes[j]=sourceCenter+sourceBasis*q/2;targetNodes[j]=targetCenter+tree->basis()*q/2;
        }
        std::map<double,Eigen::VectorXd> coefficients;
        for(std::size_t i=0;i<sources.size();++i)
        {
            auto [it,inserted]=coefficients.try_emplace(sources[i]->nu,Eigen::VectorXd::Zero(6*P));
            const auto values=moments(geometry_[i],sourceCenter,2*sourceBasis.inverse(),order);const auto& tau=geometry_[i].tau;
            const double q[6]={tau(0,0),tau(0,1),tau(0,2),tau(1,1),tau(1,2),tau(2,2)};
            for(int j=0;j<P;++j) { for(int c=0;c<6;++c) { it->second[6*j+c]+=values[j]*q[c]; } }
        }
        for(const auto& group:coefficients)
        {
            std::vector<double> key{double(order),double(lattice.cols()),group.first};
            append(key,Vector(sourceCenter-targetCenter));append(key,sourceBasis);append(key,tree->basis());
            for(int j=0;j<lattice.cols();++j) { append(key,Vector(lattice.col(j))); }
            for(const auto& shift:imageShifts) { append(key,shift); }
            const auto block=FMMTranslationCache::get({std::type_index(typeid(PeriodicInclusionKernel)),key},[&]()
            {
                PeriodicInclusionKernel kernel(lattice,group.first);
                std::map<std::array<double,3>,std::size_t> lookup;std::vector<Vector> displacements;std::vector<std::size_t> ids(P*P);
                for(int a=0;a<P;++a) { for(int b=0;b<P;++b)
                {
                    const Vector r=targetNodes[a]-sourceNodes[b];const std::array<double,3> k{r[0],r[1],r[2]};
                    const auto [it,inserted]=lookup.emplace(k,displacements.size());if(inserted) { displacements.push_back(r); }ids[a*P+b]=it->second;
                } }
                std::vector<Eigen::Matrix<double,6,6>> values(displacements.size());std::exception_ptr failure;std::mutex mutex;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
                for(std::size_t j=0;j<displacements.size();++j)
                {
                    try { values[j]=kernel.exterior(displacements[j],imageShifts); }
                    catch(...) { std::lock_guard<std::mutex> lock(mutex);if(!failure) { failure=std::current_exception(); } }
                }
                if(failure) { std::rethrow_exception(failure); }
                FMMTranslationBlock result;result.dense.resize(6*P,6*P);
                for(int a=0;a<P;++a) { for(int b=0;b<P;++b) { result.dense.block<6,6>(6*a,6*b)=values[ids[a*P+b]]; } }
                return result;
            });
            const Eigen::VectorXd value=block->dense*group.second;
            for(int j=0;j<6*P;++j) { periodicLocals[j]+=value[j]; }
        }
    }
    void prepare(const std::vector<Vector>& points)
    {
        if(tree->revision()!=revision) { throw std::logic_error("Stale inclusion FMM tree"); }
        auto next=targets;
        for(const auto& x:points) { const auto b=leaf(*tree,x);next.emplace(b,tree->cellCenter(tree->depth(),b)); }
        if(next.size()==targets.size()) { return; }
        // Prepare only newly registered leaf cells, retaining all existing compact M2L locals.
        std::vector<std::pair<std::size_t,Vector>> added;
        for(const auto& item:next) { if(!extentLeaves.count(item.first)) { added.push_back(item); } }
        auto prepared=prepareCompactLeaves(added);
        Ex ex;
        for(auto& ch:channels)
        {
            Positions points_;std::set<std::size_t> active;
            for(const auto& item:next)
            {
                const auto b=leaf(*ch.tree,item.second);
                if(active.insert(b).second)
                { const Vector x=ch.tree->cellCenter(ch.tree->depth(),b);for(int c=0;c<3;++c) { points_[c].push_back(x[c]); } }
            }
            if(active==ch.targetLeaves) { continue; }
            FMMInteractionOptions opt;opt.localImageShifts=imageShifts;opt.separationFactor=inclusionSeparationFactor;opt.externalNear=true;opt.buildShortNeighbors=false;opt.interpolationOrder=order;
            opt.translationCacheBytes=budget;opt.m2lUseSVD=svd;opt.m2lSVDTolerance=svdTolerance;
            const auto handle=registrations.manager->kernel<InclusionStressKernelFamily>(ch.kernelName);
            registrations.manager->unregisterInteraction(ch.interactionName);
            auto plan=registrations.manager->registerInteraction<Interaction>(ch.interactionName,handle,ex,ch.tree,ch.markers,points_,opt);
            plan->setIntegratedLeafMoments(ch.coefficients);
            View strengths("inclusion occupancy markers",ch.markers[0].size(),6),out("inclusion target markers",points_[0].size(),6);
            Kokkos::deep_copy(ex,strengths,0.0);plan->evaluateLong(strengths,out);
            ch.locals=plan->hostLeafLocals();ch.interaction=std::move(plan);ch.targetLeaves=std::move(active);
        }
        for(std::size_t i=0;i<added.size();++i) { extentLeaves.emplace(added[i].first,std::move(prepared[i])); }
        targets=std::move(next);++builds;
    }
    Matrix stress(const Vector& x) const
    {
        if(tree->revision()!=revision||!targets.count(leaf(*tree,x))) { throw std::logic_error("Unregistered/stale inclusion FMM target"); }
        Matrix result=Matrix::Zero();double sum[6]={};const int P=order*order*order;
        const auto bFine=leaf(*tree,x);const auto& extent=extentLeaves.at(bFine);
        for(const auto& item:extent.direct) { result+=sources[item.source]->stress(x-imageShifts[item.image]); }
        if(!extent.locals.empty())
        {
            double w[3][6];weights(order,2*(1<<tree->depth())*tree->inverseBasis()*(x-tree->cellCenter(tree->depth(),bFine)),w);
            for(int j=0;j<P;++j)
            {
                const double weight=w[0][j%order]*w[1][(j/order)%order]*w[2][j/(order*order)];
                for(int c=0;c<6;++c) { sum[c]+=weight*extent.locals[j][c]; }
            }
        }
        if(!periodicLocals.empty())
        {
            double w[3][6];weights(order,2*tree->fractional(x)-Vector::Ones(),w);
            for(int j=0;j<P;++j)
            { const double weight=w[0][j%order]*w[1][(j/order)%order]*w[2][j/(order*order)];for(int c=0;c<6;++c) { sum[c]+=weight*periodicLocals[6*j+c]; } }
        }
        for(const auto& ch:channels)
        {
            const auto b=leaf(*ch.tree,x);const int n=1<<ch.tree->depth();double w[3][6];
            weights(order,2*n*ch.tree->inverseBasis()*(x-ch.tree->cellCenter(ch.tree->depth(),b)),w);
            for(int j=0;j<P;++j)
            {
                const double weight=w[0][j%order]*w[1][(j/order)%order]*w[2][j/(order*order)];
                for(int c=0;c<6;++c) { sum[c]+=weight*ch.locals[(b*P+j)*6+c]; }
            }

        }
        result(0,0)+=sum[0];result(0,1)+=sum[1];result(1,0)+=sum[1];result(0,2)+=sum[2];result(2,0)+=sum[2];
        result(1,1)+=sum[3];result(1,2)+=sum[4];result(2,1)+=sum[4];result(2,2)+=sum[5];return result;
    }
};
InclusionStressEvaluator::InclusionStressEvaluator(std::shared_ptr<FMMManager> m,std::shared_ptr<const BoxTree<3>> t,const Sources& src,int p,std::size_t bytes,bool svd,double tol,const Eigen::MatrixXd& lattice)
    :impl_(std::make_unique<Impl>(std::move(m),std::move(t),src,p,bytes,svd,tol,lattice)) {}
InclusionStressEvaluator::~InclusionStressEvaluator()=default;
bool InclusionStressEvaluator::matches(const BoxTree<3>& tree,const Sources& sources) const
{
    if(&tree!=impl_->tree.get()||tree.revision()!=impl_->revision||sources!=impl_->sources) { return false; }
    for(std::size_t i=0;i<sources.size();++i) { if(geometry(*sources[i],tree).key!=impl_->geometry_[i].key) { return false; } }
    return true;
}
void InclusionStressEvaluator::registerTargets(const std::vector<Vector>& x) { auto normalized=x;for(auto& p:normalized) { p=impl_->canonical(p); }impl_->prepare(normalized); }
bool InclusionStressEvaluator::hasTarget(const Vector& x) const
{ return impl_->tree->revision()==impl_->revision&&impl_->targets.count(leaf(*impl_->tree,impl_->canonical(x))); }
Matrix InclusionStressEvaluator::stressAt(const Vector& x) const { return impl_->stress(impl_->canonical(x)); }
const std::vector<int>& InclusionStressEvaluator::sourceLevels() const { return impl_->levels; }
std::size_t InclusionStressEvaluator::targetBuildCount() const { return impl_->builds; }
std::size_t InclusionStressEvaluator::directSourceCount(const Vector& x) const
{ if(!hasTarget(x)) { throw std::logic_error("Unregistered/stale inclusion target"); }return impl_->extentLeaves.at(leaf(*impl_->tree,impl_->canonical(x))).direct.size(); }
std::size_t InclusionStressEvaluator::compactM2LSourceCount(const Vector& x) const
{ if(!hasTarget(x)) { throw std::logic_error("Unregistered/stale inclusion target"); }return impl_->extentLeaves.at(leaf(*impl_->tree,impl_->canonical(x))).compactSources; }
#else
struct InclusionStressEvaluator::Impl {};
InclusionStressEvaluator::InclusionStressEvaluator(std::shared_ptr<FMMManager>,std::shared_ptr<const BoxTree<3>>,const Sources&,int,std::size_t,bool,double,const Eigen::MatrixXd&)
{ throw std::runtime_error("Inclusion FMM requires Kokkos"); }
InclusionStressEvaluator::~InclusionStressEvaluator()=default;
bool InclusionStressEvaluator::matches(const BoxTree<3>&,const Sources&) const { return false; }
void InclusionStressEvaluator::registerTargets(const std::vector<Eigen::Vector3d>&) { throw std::runtime_error("Inclusion FMM requires Kokkos"); }
bool InclusionStressEvaluator::hasTarget(const Eigen::Vector3d&) const { return false; }
Eigen::Matrix3d InclusionStressEvaluator::stressAt(const Eigen::Vector3d&) const { throw std::runtime_error("Inclusion FMM requires Kokkos"); }
const std::vector<int>& InclusionStressEvaluator::sourceLevels() const { throw std::runtime_error("Inclusion FMM requires Kokkos"); }
std::size_t InclusionStressEvaluator::targetBuildCount() const { return 0; }
std::size_t InclusionStressEvaluator::directSourceCount(const Eigen::Vector3d&) const { throw std::runtime_error("Inclusion FMM requires Kokkos"); }
std::size_t InclusionStressEvaluator::compactM2LSourceCount(const Eigen::Vector3d&) const { throw std::runtime_error("Inclusion FMM requires Kokkos"); }
#endif
}
