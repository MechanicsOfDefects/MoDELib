/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_SRCDFastStep_H_
#define model_SRCDFastStep_H_

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#include <Eigen/SparseLU>
#include <unsupported/Eigen/IterativeSolvers>

#include <GaussLegendre.h>
#include <SRCDAdmissible.h>
#include <SRCDMeshes.h>
#include <SRCDRightHandSide.h>
#include <SRCDTransport.h>

namespace model
{
    /*! The reaction of the steady mobile block at a quadrature point (manuscript sec:fem): the rate r_s (n) at the
     *  concentrations c (n) and, when jacobian is not null, dr_s/dc_t at jacobian[s*n+t]. The element and point let an
     *  implementation read a field interpolated to the point (the immobile state, SRCDMobileReaction).
     */
    struct SRCDFastStepReaction
    {
        virtual ~SRCDFastStepReaction() {}
        virtual int species() const=0;
        virtual void evaluate(const int& element,const int& point,const double* x,const double* c,double* rate,
                              double* jacobian) const=0;
    };

    /*! The fast step's controls (manuscript sec:fem, eq:forcing; the march's settings, which are also the run's). */
    struct SRCDFastStepSettings
    {
        double tolerance=1e-5;          // the relative increment of the field, the largest over the species
        int maxIterations=50;
        double floor=1e-20;             // applied once to the free unknowns at the end; NaN: none
        bool forcing=true;              // eq:forcing: the inexact Newton; false: every solve to gmresTolerance
        double gmresTolerance=1e-12;
        double forcingFirst=1e-6, forcingFactor=1e-3, forcingFloor=1e-12;
        int gmresRestart=100, gmresMaxRestarts=20;
        double damping=0.7;             // the node-block Jacobi smoother's damping
        int smoothingSteps=2;
        bool keepCoarse=true;           // "per_solve": the coarse factorizations of the first tangent kept through a solve

        void check() const
        {
            if(!(tolerance>0.0) || maxIterations<1) throw std::invalid_argument("SRCDFastStep: tolerance > 0, maxIterations >= 1");
            if(!(gmresTolerance>0.0) || !(forcingFirst>0.0) || !(forcingFactor>0.0) || !(forcingFloor>0.0))
                throw std::invalid_argument("SRCDFastStep: the linear tolerances are positive");
            if(forcingFloor>forcingFirst) throw std::invalid_argument("SRCDFastStep: forcingFloor <= forcingFirst");
            if(gmresRestart<1 || gmresMaxRestarts<1 || smoothingSteps<0) throw std::invalid_argument("SRCDFastStep: GMRES and smoother counts");
        }

        //! The relative residual asked of linear solve `iteration` (0: the start) after the last increment (eq:forcing).
        double linearTolerance(const int& iteration,const double& lastError) const
        {
            if(!forcing) return gmresTolerance;
            const double wanted(iteration<=1? forcingFirst : forcingFactor*lastError);
            return std::max(forcingFloor,std::min(forcingFirst,wanted));
        }
    };

    struct SRCDFastStepResult
    {
        std::vector<double> values;          // nodes x species, by MoDELib's node ID
        bool converged=false;
        int iterations=0;
        std::vector<double> errors;          // the relative increment after each Newton step
        std::vector<double> residualNorms;   // ||F|| on the free unknowns before each step, and after the last
        std::vector<int> linearIterations;   // Eigen's GMRES, each linear solve (the start first)
        std::vector<double> linearResiduals; // ||b - A x|| / ||b|| after each solve (the true residual)
        std::vector<double> linearEstimates; // GMRES's own estimate at its last call (the left-preconditioned residual)
        std::vector<int> linearCalls;        // the calls of Eigen's GMRES each solve took (restarted from its iterate)
        std::vector<double> linearTolerances;
        int coarseFactorizations=0;
        bool coarseLU=false;
        int floored=0;
        double wallSeconds=0.0;
    };

    /*! The steady anisotropic reaction-diffusion problem of the mobile block on the ten-node space of an SRCDMesh
     *  (manuscript sec:fem, eq:fe-residual, eq:fe-tangent; the plan's PR 8):
     *
     *    F_A^s = s_s [ -int grad N_A . D_s grad c_s + int N_A (r_s(c) + g_s) ],   s_s = 3 / tr D_s,
     *
     *  with the four-point rule (GaussLegendre<3,4>, exact for the quadratic stiffness), the shape functions of
     *  LagrangeElement<3,2> and the element's affine map. The species' tensors are rotated per region (C2G D C2G^T).
     *  The absorbing faces fix their six nodes at the Dirichlet values (eq:bc); a reflecting face needs nothing.
     *
     *  The sums are written out: MoDELib's weak-form expressions (BilinearWeakForm) integrate a product of shape
     *  functions with a known coefficient, not a pointwise nonlinear rate with its Jacobian, so the assembly loops over
     *  the elements' quadrature points itself (a finding of PR 8).
     *
     *  Newton's method (inexact, eq:forcing) starts from the pure-diffusion solution and takes full steps; each tangent
     *  is solved by Eigen's restarted GMRES (unsupported/Eigen/IterativeSolvers) preconditioned by a two-level method
     *  copied from AIMMS (damped node-block Jacobi and a coarse correction per species on the free vertices). Eigen's
     *  GMRES preconditions from the left and stops on that residual; AIMMS's preconditions from the right and stops on
     *  the true residual, which eq:forcing bounds: Eigen's GMRES is called again from its iterate until the true
     *  relative residual meets the tolerance, and the true residual of every solve is reported beside Eigen's estimate.
     */
    class SRCDReactionDiffusion
    {
    public:
        typedef Eigen::Matrix3d Matrix3;
        typedef Eigen::VectorXd Vector;
        typedef Eigen::SparseMatrix<double,Eigen::RowMajor,int> SparseRow;
        typedef Eigen::SparseMatrix<double> Sparse;
        typedef SRCDMesh::SpaceType::ElementType ElementType;
        typedef ElementType::BaryType BaryType;
        static constexpr int Q=4;

        struct Element
        {
            std::array<int,10> nodes;
            std::array<Eigen::Vector3d,4> vertices;
            int region=0;
            double absDet=0.0;
            std::array<std::array<double,10>,Q> N;
            std::array<Eigen::Matrix<double,3,10>,Q> gradN;
            std::array<Eigen::Vector3d,Q> x;
        };

        //! The topology of a node: its vertex IDs (a vertex: (v, v); an edge node: (v1, v2), v1 < v2).
        typedef std::pair<size_t,size_t> NodeKey;

        int n=0;                               // species
        int nodeCount=0, vertexNodes=0, freeNodes=0;
        std::vector<Element> elements;
        std::vector<Eigen::Vector3d> nodePosition;
        std::vector<NodeKey> nodeKey;
        std::vector<double> scale;             // s_s
        std::vector<double> source;            // g_s
        std::vector<char> fixed;               // per node
        std::vector<double> dirichlet;         // per node x species
        std::vector<int> freeOf, nodeOfFree;
        std::vector<std::array<int,3>> absorbingFaces;   // the absorbing triangles by their vertex nodes, in the sets' order
        double quadratureWeight[Q];
        std::array<BaryType,Q> quadratureBary;

        /*! @param scaleToMeters the mesh file's length unit in m (1e-9 for nm)
         *  @param crystalTensors one per species, in the crystal frame [m^2/s]
         *  @param rotations C2G per region (identity where none is given)
         *  @param absorbing the face sets that fix their nodes
         *  @param dirichletValue the fixed value of species s at a node's position [m]
         */
        SRCDReactionDiffusion(const SRCDMesh& mesh,const double& scaleToMeters,const std::vector<Matrix3>& crystalTensors,
                              const std::map<int,Matrix3>& rotations,const std::vector<double>& sources,
                              const std::vector<std::string>& absorbing,
                              const std::function<double(const int&,const Eigen::Vector3d&)>& dirichletValue) :
        /* init */ n(static_cast<int>(crystalTensors.size())), source(sources)
        {
            if(n<1 || static_cast<int>(source.size())!=n) throw std::invalid_argument("SRCDReactionDiffusion: one tensor and one source per species");
            if(mesh.outer==SRCDOuterFaces::periodic) throw std::invalid_argument("SRCDReactionDiffusion: periodic faces are not built (PR 8)");
            scale.resize(n);
            for(int s=0;s<n;++s)
            {
                const double tr(crystalTensors[s].trace());
                if(!(tr>0.0)) throw std::invalid_argument("SRCDReactionDiffusion: a tensor's trace is not positive");
                scale[s]=3.0/tr;
            }
            const Eigen::Matrix<double,4,4> rule(GaussLegendre<3,4>::abcsissasAndWeights());
            for(int q=0;q<Q;++q)
            {
                quadratureBary[q]<<rule(0,q),rule(1,q),rule(2,q),1.0-rule(0,q)-rule(1,q)-rule(2,q);
                quadratureWeight[q]=rule(3,q);
            }
            nodeCount=static_cast<int>(mesh.space->nodeSize());
            nodePosition.resize(nodeCount);
            nodeKey.assign(nodeCount,NodeKey(0,0));
            std::map<size_t,int> nodeOfVertex;
            std::map<std::pair<size_t,size_t>,int> nodeOfEdge;
            elements.reserve(mesh.space->elementSize());
            for(const auto& pair : mesh.space->elements())
            {
                const ElementType& ele(pair.second);
                Element e;
                e.region=static_cast<int>(ele.simplex.region->regionID);
                for(int k=0;k<4;++k) e.vertices[k]=ele.simplex.vertices()[k]->P0*scaleToMeters;
                Matrix3 B;
                for(int j=0;j<3;++j) B.col(j)=e.vertices[j]-e.vertices[3];   // bary k weighs vertex k, the last 1 - sum
                const double det(B.determinant());
                if(det==0.0) throw std::runtime_error("SRCDReactionDiffusion: a degenerate tetrahedron");
                e.absDet=std::abs(det);
                const Matrix3 inv(B.inverse());
                Eigen::Matrix<double,3,4> gradL;                              // grad lambda_k, k = 0..3
                for(int k=0;k<3;++k) gradL.col(k)=inv.row(k).transpose();
                gradL.col(3)=-(gradL.col(0)+gradL.col(1)+gradL.col(2));
                for(int a=0;a<10;++a)
                {
                    const int id(static_cast<int>(ele.node(a).gID));
                    e.nodes[a]=id;
                    const ElementType::NodeTopologyType key(ElementType::nodeTopologyKey(ele.simplex,a));
                    const NodeKey k(key.size()==1? NodeKey(key[0].first,key[0].first) : NodeKey(key[0].first,key[1].first));
                    nodeKey[id]=k;
                    // the node's position from the vertices and its barycentric coordinates: the convention checked
                    Eigen::Vector3d P(Eigen::Vector3d::Zero());
                    for(int j=0;j<4;++j) P+=ElementType::baryNodalCoordinates(a,j)*e.vertices[j];
                    if((P-ele.node(a).P0*scaleToMeters).norm()>1e-9*std::max(B.norm(),1e-300))
                        throw std::runtime_error("SRCDReactionDiffusion: a node is not where its barycentric coordinates place it");
                    // in AIMMS's arithmetic (quadratic_connectivity): the vertices scaled to meters, an edge's node
                    // 0.5 (v_i + v_j) of the scaled vertices; the midpoint taken in the mesh's unit and then scaled
                    // differs by an ulp, which moves the boundary distance of tensor-grid nodes across a shell's edge
                    // and changes which nodes the slow step deduplicates
                    if(key.size()==1) nodePosition[id]=ele.node(a).P0*scaleToMeters;
                    else
                    {
                        int ends[2]={-1,-1}, found(0);
                        for(int j=0;j<4;++j) if(ElementType::baryNodalCoordinates(a,j)==0.5 && found<2) ends[found++]=j;
                        if(found!=2) throw std::runtime_error("SRCDReactionDiffusion: an edge node without its two vertices");
                        nodePosition[id]=0.5*(e.vertices[ends[0]]+e.vertices[ends[1]]);
                    }
                    if(key.size()==1) nodeOfVertex[key[0].first]=id;
                    else nodeOfEdge[std::make_pair(key[0].first,key[1].first)]=id;
                }
                for(int q=0;q<Q;++q)
                {
                    const Eigen::Matrix<double,1,10> N(ElementType::sf(quadratureBary[q]));
                    const Eigen::Matrix<double,4,10> dN(ElementType::diff(quadratureBary[q]));
                    for(int a=0;a<10;++a) e.N[q][a]=N(a);
                    e.gradN[q]=gradL*dN;
                    e.x[q]=Eigen::Vector3d::Zero();
                    for(int k=0;k<4;++k) e.x[q]+=quadratureBary[q](k)*e.vertices[k];
                }
                elements.push_back(e);
            }
            vertexNodes=static_cast<int>(nodeOfVertex.size());
            if(vertexNodes+static_cast<int>(nodeOfEdge.size())!=nodeCount) throw std::runtime_error("SRCDReactionDiffusion: nodes by topology");
            // the tensors of each element
            tensors.resize(elements.size()*n);
            for(size_t m=0;m<elements.size();++m)
            {
                const auto it(rotations.find(elements[m].region));
                const Matrix3 R(it==rotations.end()? Matrix3::Identity() : it->second);
                for(int s=0;s<n;++s) tensors[m*n+s]=R*crystalTensors[s]*R.transpose();
            }
            // the fixed nodes: the six nodes of every absorbing triangle
            fixed.assign(nodeCount,0);
            dirichlet.assign(static_cast<size_t>(nodeCount)*n,0.0);
            for(const std::string& name : absorbing)
            {
                const auto set(mesh.faces.find(name));
                if(set==mesh.faces.end()) throw std::invalid_argument("SRCDReactionDiffusion: no face set "+name);
                for(const auto& t : set->second)
                {
                    absorbingFaces.push_back({nodeOfVertex.at(t[0]),nodeOfVertex.at(t[1]),nodeOfVertex.at(t[2])});
                    std::array<int,6> ids={nodeOfVertex.at(t[0]),nodeOfVertex.at(t[1]),nodeOfVertex.at(t[2]),
                                           nodeOfEdge.at({t[0],t[1]}),nodeOfEdge.at({t[0],t[2]}),nodeOfEdge.at({t[1],t[2]})};
                    for(const int& id : ids)
                    {
                        if(fixed[id]) continue;
                        fixed[id]=1;
                        for(int s=0;s<n;++s) dirichlet[static_cast<size_t>(id)*n+s]=dirichletValue(s,nodePosition[id]);
                    }
                }
            }
            freeOf.assign(nodeCount,-1);
            nodeOfFree.clear();
            for(int i=0;i<nodeCount;++i) if(!fixed[i]) { freeOf[i]=static_cast<int>(nodeOfFree.size()); nodeOfFree.push_back(i); }
            freeNodes=static_cast<int>(nodeOfFree.size());
            prepareGraph();
        }

        int freeUnknowns() const { return freeNodes*n; }
        double volume() const { double v(0.0); for(const auto& e : elements) v+=e.absDet/6.0; return v; }

        //! F (nodes x species, every row) and, when tangent is not null, its free values (the layout of tangentPattern).
        void assemble(const SRCDFastStepReaction& reaction,const std::vector<double>& c,std::vector<double>& F,
                      std::vector<double>* tangent) const
        {
            if(reaction.species()!=n) throw std::invalid_argument("SRCDReactionDiffusion: the reaction's species");
            diffusionProduct(c,F);
            for(size_t i=0;i<F.size();++i) F[i]=-F[i]+sourceVector[i];
            if(tangent)
            {
                tangent->assign(tangentEntries.size(),0.0);
                for(size_t k=0;k<graphIndices.size();++k)
                {
                    const int fk(freeEntry[k]);
                    if(fk<0) continue;
                    for(int s=0;s<n;++s) (*tangent)[blockPosition(fk,s,s)]=-diffusionBlocks[k*n+s];
                }
            }
            std::vector<double> cq(n), rate(n), jac(static_cast<size_t>(n)*n);
            for(size_t m=0;m<elements.size();++m)
            {
                const Element& e(elements[m]);
                for(int q=0;q<Q;++q)
                {
                    std::fill(cq.begin(),cq.end(),0.0);
                    for(int a=0;a<10;++a) for(int s=0;s<n;++s) cq[s]+=e.N[q][a]*c[static_cast<size_t>(e.nodes[a])*n+s];
                    reaction.evaluate(static_cast<int>(m),q,e.x[q].data(),cq.data(),rate.data(),tangent? jac.data() : nullptr);
                    const double w(e.absDet*quadratureWeight[q]);
                    for(int a=0;a<10;++a)
                    {
                        const double wa(w*e.N[q][a]);
                        for(int s=0;s<n;++s) F[static_cast<size_t>(e.nodes[a])*n+s]+=wa*scale[s]*rate[s];
                        if(!tangent || fixed[e.nodes[a]]) continue;
                        for(int b=0;b<10;++b)
                        {
                            const int fk(elementEntry[m*100+a*10+b]);
                            if(fk<0) continue;
                            const double wab(wa*e.N[q][b]);
                            for(int s=0;s<n;++s) for(int t=0;t<n;++t) (*tangent)[blockPosition(fk,s,t)]+=wab*scale[s]*jac[s*n+t];
                        }
                    }
                }
            }
        }

        //! int (r(c) + g) per species with the four-point rule: the net production, which leaves through the boundary.
        std::vector<double> reactionIntegral(const SRCDFastStepReaction& reaction,const std::vector<double>& c,
                                             std::vector<double>* magnitude=nullptr) const
        {
            std::vector<double> total(n,0.0), cq(n), rate(n);
            if(magnitude) magnitude->assign(n,0.0);
            for(size_t m=0;m<elements.size();++m)
            {
                const Element& e(elements[m]);
                for(int q=0;q<Q;++q)
                {
                    std::fill(cq.begin(),cq.end(),0.0);
                    for(int a=0;a<10;++a) for(int s=0;s<n;++s) cq[s]+=e.N[q][a]*c[static_cast<size_t>(e.nodes[a])*n+s];
                    reaction.evaluate(static_cast<int>(m),q,e.x[q].data(),cq.data(),rate.data(),nullptr);
                    const double w(e.absDet*quadratureWeight[q]);
                    for(int s=0;s<n;++s)
                    {
                        total[s]+=w*(rate[s]+source[s]);
                        if(magnitude) (*magnitude)[s]+=w*(std::abs(rate[s])+std::abs(source[s]));
                    }
                }
            }
            return total;
        }

        /*! The row sums of the residual divided by s_s (eq:balance-space): over the fixed rows, the boundary reaction
         *  (the flux through the absorbing faces), and over every row, which equals the reaction integral identically
         *  (sum_A N_A = 1, sum_A grad N_A = 0).
         */
        void rowSums(const SRCDFastStepReaction& reaction,const std::vector<double>& c,std::vector<double>& boundary,
                     std::vector<double>& all) const
        {
            std::vector<double> F;
            assemble(reaction,c,F,nullptr);
            boundary.assign(n,0.0);
            all.assign(n,0.0);
            for(int i=0;i<nodeCount;++i) for(int s=0;s<n;++s)
            {
                const double v(F[static_cast<size_t>(i)*n+s]/scale[s]);
                all[s]+=v;
                if(fixed[i]) boundary[s]+=v;
            }
        }

        //! The relative L2 error against u with a rule of the element (Walkington's fourteen points, exact to degree 5).
        std::vector<double> relativeL2Error(const std::vector<double>& c,
                                            const std::function<double(const int&,const Eigen::Vector3d&)>& u) const
        {
            std::vector<std::pair<BaryType,double>> rule;
            const auto orbit=[&](const std::array<double,4>& v,const double& w)
            {
                std::array<double,4> p(v);
                std::sort(p.begin(),p.end());
                do { BaryType b; b<<p[0],p[1],p[2],p[3]; rule.emplace_back(b,w); } while(std::next_permutation(p.begin(),p.end()));
            };
            const double a1(0.31088591926330060980), a2(0.092735250310891226402), cc(0.045503704125649649492);
            orbit({a1,a1,a1,1.0-3.0*a1},0.018781320953002641800);
            orbit({a2,a2,a2,1.0-3.0*a2},0.012248840519393658257);
            orbit({cc,cc,0.5-cc,0.5-cc},0.0070910034628469110730);
            std::vector<double> error(n,0.0), norm(n,0.0);
            for(const Element& e : elements)
            {
                for(const auto& point : rule)
                {
                    const Eigen::Matrix<double,1,10> N(ElementType::sf(point.first));
                    Eigen::Vector3d x(Eigen::Vector3d::Zero());
                    for(int k=0;k<4;++k) x+=point.first(k)*e.vertices[k];
                    const double w(e.absDet*point.second);
                    for(int s=0;s<n;++s)
                    {
                        double value(0.0);
                        for(int a=0;a<10;++a) value+=N(a)*c[static_cast<size_t>(e.nodes[a])*n+s];
                        const double exact(u(s,x));
                        error[s]+=w*(value-exact)*(value-exact);
                        norm[s]+=w*exact*exact;
                    }
                }
            }
            for(int s=0;s<n;++s) error[s]=std::sqrt(error[s]/norm[s]);
            return error;
        }

        double meanEdge() const
        {
            std::map<std::pair<int,int>,double> edges;
            for(const Element& e : elements)
                for(int i=0;i<4;++i) for(int j=i+1;j<4;++j)
                    edges[{std::min(e.nodes[i],e.nodes[j]),std::max(e.nodes[i],e.nodes[j])}]=(e.vertices[i]-e.vertices[j]).norm();
            double sum(0.0);
            for(const auto& edge : edges) sum+=edge.second;
            return sum/static_cast<double>(edges.size());
        }

        /*! The steady solve: Newton's method with full steps (sec:fem), each tangent solved by Eigen's GMRES with the
         *  two-level preconditioner, the floor applied once at the end. It starts from the pure-diffusion solution (the
         *  first fast step of a march, which needs absorbing faces), or, when start is given (nodes x species, the free
         *  entries read; the march's warm start, sec:split), from that field with the fixed values.
         */
        SRCDFastStepResult solve(const SRCDFastStepReaction& reaction,const SRCDFastStepSettings& o,
                                 const std::vector<double>* start=nullptr) const;

        //! A new constant source g_s (the cascade production at another dose rate): the source vector made again.
        void setSources(const std::vector<double>& sources)
        {
            if(static_cast<int>(sources.size())!=n) throw std::invalid_argument("SRCDReactionDiffusion: one source per species");
            source=sources;
            assembleSources();
        }

    private:
        std::vector<Matrix3> tensors;           // elements x species, rotated
        std::vector<int> graphIndptr, graphIndices;
        std::vector<double> diffusionBlocks;    // nnz x species, scaled by s_s
        std::vector<double> sourceVector;       // nodes x species: s_s int N_A g_s
        std::vector<int> freeIndptr, freeIndices, freeEntry, freeDiagonal;
        std::vector<int> elementEntry;          // per element and (a, b): the free entry, -1 when either node is fixed
        std::vector<int> tangentEntries;        // the tangent's inner indices (free unknowns, row-major blocks)
        std::vector<int> tangentOuter;
        std::vector<int> diffusionEntries, diffusionOuter;   // the species-diagonal operator's pattern

        friend class SRCDTwoLevelPreconditioner;

        size_t blockPosition(const int& fk,const int& s,const int& t) const
        {   // free entry fk = (row r, column c): its value of the unknowns (r, s), (c, t)
            const int r(freeRowOf[fk]);
            const int L(freeIndptr[r+1]-freeIndptr[r]);
            return static_cast<size_t>(freeIndptr[r])*n*n+static_cast<size_t>(s)*L*n+static_cast<size_t>(fk-freeIndptr[r])*n+t;
        }
        std::vector<int> freeRowOf;             // per free entry: its row

        int entry(const int& row,const int& col) const
        {
            const int* begin(graphIndices.data()+graphIndptr[row]);
            const int* end(graphIndices.data()+graphIndptr[row+1]);
            const int* it(std::lower_bound(begin,end,col));
            if(it==end || *it!=col) throw std::logic_error("SRCDReactionDiffusion: the node graph misses a coupling");
            return static_cast<int>(it-graphIndices.data());
        }

        void prepareGraph()
        {
            std::vector<std::vector<int>> adjacency(nodeCount);
            for(const Element& e : elements) for(int a=0;a<10;++a) for(int b=0;b<10;++b) adjacency[e.nodes[a]].push_back(e.nodes[b]);
            graphIndptr.assign(nodeCount+1,0);
            graphIndices.clear();
            for(int r=0;r<nodeCount;++r)
            {
                auto& row(adjacency[r]);
                std::sort(row.begin(),row.end());
                row.erase(std::unique(row.begin(),row.end()),row.end());
                graphIndices.insert(graphIndices.end(),row.begin(),row.end());
                graphIndptr[r+1]=static_cast<int>(graphIndices.size());
                std::vector<int>().swap(row);
            }
            freeIndptr.assign(freeNodes+1,0);
            freeIndices.clear();
            freeEntry.assign(graphIndices.size(),-1);
            freeDiagonal.assign(freeNodes,-1);
            freeRowOf.clear();
            for(int r=0;r<nodeCount;++r)
            {
                const int row(freeOf[r]);
                if(row<0) continue;
                for(int k=graphIndptr[r];k<graphIndptr[r+1];++k)
                {
                    const int col(freeOf[graphIndices[k]]);
                    if(col<0) continue;
                    freeEntry[k]=static_cast<int>(freeIndices.size());
                    if(col==row) freeDiagonal[row]=static_cast<int>(freeIndices.size());
                    freeIndices.push_back(col);
                    freeRowOf.push_back(row);
                }
                freeIndptr[row+1]=static_cast<int>(freeIndices.size());
            }
            // the tangent's pattern on the free unknowns (row-major: unknown (r, s); columns (c, t) ascending)
            tangentOuter.assign(static_cast<size_t>(freeNodes)*n+1,0);
            tangentEntries.resize(freeIndices.size()*n*n);
            diffusionOuter.assign(static_cast<size_t>(freeNodes)*n+1,0);
            diffusionEntries.resize(freeIndices.size()*n);
            for(int r=0;r<freeNodes;++r)
            {
                const int L(freeIndptr[r+1]-freeIndptr[r]);
                for(int s=0;s<n;++s)
                {
                    const size_t row(static_cast<size_t>(r)*n+s);
                    tangentOuter[row]=freeIndptr[r]*n*n+s*L*n;
                    tangentOuter[row+1]=tangentOuter[row]+L*n;
                    diffusionOuter[row]=freeIndptr[r]*n+s*L;
                    diffusionOuter[row+1]=diffusionOuter[row]+L;
                    for(int k=freeIndptr[r];k<freeIndptr[r+1];++k)
                    {
                        for(int t=0;t<n;++t) tangentEntries[tangentOuter[row]+(k-freeIndptr[r])*n+t]=freeIndices[k]*n+t;
                        diffusionEntries[diffusionOuter[row]+(k-freeIndptr[r])]=freeIndices[k]*n+s;
                    }
                }
            }
            elementEntry.assign(elements.size()*100,-1);
            for(size_t m=0;m<elements.size();++m)
                for(int a=0;a<10;++a) for(int b=0;b<10;++b)
                    elementEntry[m*100+a*10+b]=freeEntry[entry(elements[m].nodes[a],elements[m].nodes[b])];
            // the diffusion blocks
            diffusionBlocks.assign(graphIndices.size()*n,0.0);
            for(size_t m=0;m<elements.size();++m)
            {
                const Element& e(elements[m]);
                for(int q=0;q<Q;++q)
                {
                    const double w(e.absDet*quadratureWeight[q]);
                    for(int s=0;s<n;++s)
                    {
                        const Eigen::Matrix<double,3,10> DG(tensors[m*n+s]*e.gradN[q]);
                        for(int a=0;a<10;++a) for(int b=0;b<10;++b)
                            diffusionBlocks[static_cast<size_t>(entry(e.nodes[a],e.nodes[b]))*n+s]+=w*scale[s]*e.gradN[q].col(a).dot(DG.col(b));
                    }
                }
            }
            assembleSources();
        }

        //! The source vector s_s int N_A g_s (the same sums, in the same order, as before setSources existed).
        void assembleSources()
        {
            sourceVector.assign(static_cast<size_t>(nodeCount)*n,0.0);
            for(size_t m=0;m<elements.size();++m)
            {
                const Element& e(elements[m]);
                for(int q=0;q<Q;++q)
                {
                    const double w(e.absDet*quadratureWeight[q]);
                    for(int a=0;a<10;++a) for(int s=0;s<n;++s)
                        sourceVector[static_cast<size_t>(e.nodes[a])*n+s]+=w*scale[s]*e.N[q][a]*source[s];
                }
            }
        }

        //! K c (every row), K the scaled species-diagonal diffusion blocks.
        void diffusionProduct(const std::vector<double>& c,std::vector<double>& out) const
        {
            out.assign(c.size(),0.0);
            for(int r=0;r<nodeCount;++r)
                for(int k=graphIndptr[r];k<graphIndptr[r+1];++k)
                    for(int s=0;s<n;++s) out[static_cast<size_t>(r)*n+s]+=diffusionBlocks[static_cast<size_t>(k)*n+s]*c[static_cast<size_t>(graphIndices[k])*n+s];
        }

    public:
        //! The tangent's values (assemble) as a sparse matrix on the free unknowns.
        SparseRow tangentMatrix(const std::vector<double>& values) const
        {
            const int size(freeUnknowns());
            return Eigen::Map<const SparseRow>(size,size,static_cast<int>(values.size()),tangentOuter.data(),tangentEntries.data(),values.data());
        }

        //! The scaled diffusion operator K on the free unknowns (the start's operator, species-diagonal).
        SparseRow diffusionMatrix() const
        {
            std::vector<double> values(diffusionEntries.size(),0.0);
            for(size_t k=0;k<graphIndices.size();++k)
            {
                const int fk(freeEntry[k]);
                if(fk<0) continue;
                const int r(freeRowOf[fk]);
                for(int s=0;s<n;++s) values[diffusionOuter[static_cast<size_t>(r)*n+s]+(fk-freeIndptr[r])]=diffusionBlocks[k*n+s];
            }
            const int size(freeUnknowns());
            return SparseRow(Eigen::Map<const SparseRow>(size,size,static_cast<int>(values.size()),diffusionOuter.data(),diffusionEntries.data(),values.data()));
        }

        bool isVertexNode(const int& node) const { return nodeKey[node].first==nodeKey[node].second; }
        std::vector<double> sourceRows() const { return sourceVector; }
        void diffusionRows(const std::vector<double>& c,std::vector<double>& Kc) const { diffusionProduct(c,Kc); }
    };

    /*! The two-level preconditioner of AIMMS's fast step, copied (anisotropic_reaction_diffusion.hpp, the class
     *  TwoLevelPreconditioner; include/SRCD/COPIED_FROM_AIMMS.md) as an Eigen preconditioner: two damped node-block
     *  Jacobi sweeps (the inverses of the n x n diagonal blocks), a coarse correction per species on the free vertices
     *  (P: 1 at a vertex, 1/2 and 1/2 at an edge node from its free ends; the Galerkin operator P^T A_ss P factorized
     *  by SimplicialLDLT when symmetric, else SparseLU), then two more sweeps. The coarse factorizations of the first
     *  operator of a kind are kept through a solve ("per_solve"); a new tangent rebinds the inverse blocks only.
     */
    class SRCDTwoLevelPreconditioner
    {
    public:
        typedef SRCDReactionDiffusion::Vector Vector;
        typedef SRCDReactionDiffusion::SparseRow SparseRow;
        typedef SRCDReactionDiffusion::Sparse Sparse;

        SRCDTwoLevelPreconditioner(const SRCDReactionDiffusion& problem,const double& damping,const int& steps) :
        /* init */ p(problem), damping_(damping), steps_(steps)
        {
            std::vector<int> coarseOf(p.nodeCount,-1);
            coarseCount=0;
            for(int i=0;i<p.nodeCount;++i) if(!p.fixed[i] && p.isVertexNode(i)) coarseOf[i]=coarseCount++;
            std::map<size_t,int> nodeOfVertex;
            for(int i=0;i<p.nodeCount;++i) if(p.isVertexNode(i)) nodeOfVertex[p.nodeKey[i].first]=i;
            std::vector<Eigen::Triplet<double>> triplets;
            for(int row=0;row<p.freeNodes;++row)
            {
                const int node(p.nodeOfFree[row]);
                if(p.isVertexNode(node)) triplets.emplace_back(row,coarseOf[node],1.0);
                else
                {
                    for(const size_t& end : {p.nodeKey[node].first,p.nodeKey[node].second})
                    {
                        const int c(coarseOf[nodeOfVertex.at(end)]);
                        if(c>=0) triplets.emplace_back(row,c,0.5);
                    }
                }
            }
            P.resize(p.freeNodes,coarseCount);
            P.setFromTriplets(triplets.begin(),triplets.end());
            Pt=P.transpose();
        }

        //! Bind to A (the start's diffusion operator, diagonal kind, or a tangent): the inverse blocks always, the
        //! coarse operators when they are not kept or the kind changed.
        void bind(const SparseRow& A,const bool& diagonalKind,const bool& keepCoarse)
        {
            A_=&A;
            inverseBlocks();
            if(!keepCoarse || coarse.empty() || diagonalKind!=kind)
            {
                kind=diagonalKind;
                buildCoarse();
                ++factorizations;
            }
        }

        int coarseFactorizations() const { return factorizations; }
        bool coarseLU() const { return lu; }

        Vector solve(const Vector& r) const
        {
            Vector x(Vector::Zero(r.size()));
            for(int i=0;i<steps_;++i) smooth(r,x,i==0);
            coarseCorrection(r,x);
            for(int i=0;i<steps_;++i) smooth(r,x,false);
            return x;
        }

        // what Eigen's iterative solvers ask of a preconditioner
        Eigen::ComputationInfo info() const { return Eigen::Success; }

    private:
        struct Coarse
        {
            Eigen::SimplicialLDLT<Sparse> ldlt;
            Eigen::SparseLU<Sparse> lu;
            bool useLU=false;
        };

        void inverseBlocks()
        {
            const int n(p.n);
            inverse.assign(static_cast<size_t>(p.freeNodes)*n*n,0.0);
            Eigen::MatrixXd block(n,n);
            for(int row=0;row<p.freeNodes;++row)
            {
                block.setZero();
                for(int s=0;s<n;++s)
                    for(SparseRow::InnerIterator it(*A_,row*n+s);it;++it)
                        if(it.col()/n==row) block(s,it.col()%n)=it.value();
                const Eigen::MatrixXd inv(block.inverse());
                for(int s=0;s<n;++s) for(int t=0;t<n;++t) inverse[(static_cast<size_t>(row)*n+s)*n+t]=inv(s,t);
            }
        }

        void buildCoarse()
        {
            const int n(p.n);
            coarse.clear();
            lu=false;
            for(int s=0;s<n;++s)
            {
                std::vector<Eigen::Triplet<double>> triplets;
                for(int row=0;row<p.freeNodes;++row)
                    for(SparseRow::InnerIterator it(*A_,row*n+s);it;++it)
                        if(it.col()%n==s) triplets.emplace_back(row,static_cast<int>(it.col()/n),it.value());
                Sparse Ass(p.freeNodes,p.freeNodes);
                Ass.setFromTriplets(triplets.begin(),triplets.end());
                Sparse C(Pt*Ass*P);
                C.makeCompressed();
                auto solver(std::make_unique<Coarse>());
                const Sparse difference(C-Sparse(C.transpose()));
                const bool symmetric(difference.norm()<=1e-12*C.norm());
                bool done(false);
                if(symmetric)
                {
                    solver->ldlt.compute(C);
                    done=solver->ldlt.info()==Eigen::Success && solver->ldlt.vectorD().allFinite()
                         && (solver->ldlt.vectorD().array()!=0.0).all();
                }
                if(!done)
                {
                    solver->lu.compute(C);
                    if(solver->lu.info()!=Eigen::Success) throw std::runtime_error("SRCDTwoLevelPreconditioner: a coarse operator is singular");
                    solver->useLU=true;
                    lu=true;
                }
                coarse.push_back(std::move(solver));
            }
        }

        //! x += damping D^-1 (r - A x); at x = 0 the product is not formed
        void smooth(const Vector& r,Vector& x,const bool& zero) const
        {
            const int n(p.n);
            const Vector Ax(zero? Vector(Vector::Zero(r.size())) : Vector((*A_)*x));
            for(int node=0;node<p.freeNodes;++node)
            {
                const double* inv(inverse.data()+static_cast<size_t>(node)*n*n);
                for(int s=0;s<n;++s)
                {
                    double sum(0.0);
                    for(int t=0;t<n;++t) sum+=inv[s*n+t]*(r[node*n+t]-Ax[node*n+t]);
                    x[node*n+s]+=damping_*sum;
                }
            }
        }

        void coarseCorrection(const Vector& r,Vector& x) const
        {
            const int n(p.n);
            const Vector Ax((*A_)*x);
            Vector residual(p.freeNodes);
            for(int s=0;s<n;++s)
            {
                for(int node=0;node<p.freeNodes;++node) residual[node]=r[node*n+s]-Ax[node*n+s];
                const Vector b(Pt*residual);
                const Vector correction(coarse[s]->useLU? Vector(coarse[s]->lu.solve(b)) : Vector(coarse[s]->ldlt.solve(b)));
                const Vector fine(P*correction);
                for(int node=0;node<p.freeNodes;++node) x[node*n+s]+=fine[node];
            }
        }

        const SRCDReactionDiffusion& p;
        const SparseRow* A_=nullptr;
        double damping_;
        int steps_;
        int coarseCount=0;
        Sparse P, Pt;
        std::vector<double> inverse;
        std::vector<std::unique_ptr<Coarse>> coarse;
        bool kind=false, lu=false;
        int factorizations=0;
    };

    inline SRCDFastStepResult SRCDReactionDiffusion::solve(const SRCDFastStepReaction& reaction,const SRCDFastStepSettings& o,
                                                           const std::vector<double>* start) const
    {
        o.check();
        if(start && start->size()!=static_cast<size_t>(nodeCount)*n) throw std::invalid_argument("SRCDFastStep: the start is nodes x species");
        if(!start && freeNodes==nodeCount)
            throw std::invalid_argument("SRCDFastStep: a start from the pure-diffusion solution needs absorbing faces (a closed "
                                        "crystal has none); start from a given field");
        const auto started(std::chrono::steady_clock::now());
        SRCDFastStepResult result;
        std::vector<double> c(static_cast<size_t>(nodeCount)*n,0.0);
        for(int i=0;i<nodeCount;++i) if(fixed[i]) for(int s=0;s<n;++s) c[static_cast<size_t>(i)*n+s]=dirichlet[static_cast<size_t>(i)*n+s];
        const auto gatherFree=[&](const std::vector<double>& full)
        {
            Vector v(freeUnknowns());
            for(int r=0;r<freeNodes;++r) for(int s=0;s<n;++s) v[r*n+s]=full[static_cast<size_t>(nodeOfFree[r])*n+s];
            return v;
        };
        SRCDTwoLevelPreconditioner M(*this,o.damping,o.smoothingSteps);
        const auto linearSolve=[&](const SparseRow& A,const Vector& b,const double& tolerance,const bool& diagonalKind)
        {
            M.bind(A,diagonalKind,o.keepCoarse);
            Vector x(Vector::Zero(b.size()));
            const double bNorm(b.norm());
            const Eigen::Index budget(static_cast<Eigen::Index>(o.gmresRestart)*o.gmresMaxRestarts);
            Eigen::Index total(0);
            int calls(0);
            double trueResidual(bNorm==0.0? 0.0 : 1.0), estimate(0.0);
            // eq:forcing bounds the true relative residual. Eigen's GMRES preconditions from the left and stops on
            // that residual relative to its start; it is called again from its own iterate, asked for the reduction
            // the true residual still needs (halved), until the true residual meets the tolerance.
            while(trueResidual>tolerance && total<budget)
            {
                const double asked(calls==0? tolerance : 0.5*tolerance/trueResidual);
                Eigen::Index iterations(budget-total);
                estimate=asked;
                Eigen::internal::gmres(A,b,x,M,iterations,static_cast<Eigen::Index>(o.gmresRestart),estimate);
                total+=iterations;
                ++calls;
                trueResidual=(b-A*x).norm()/bNorm;
                if(iterations==0) break;
            }
            result.linearIterations.push_back(static_cast<int>(total));
            result.linearCalls.push_back(calls);
            result.linearResiduals.push_back(trueResidual);
            result.linearEstimates.push_back(estimate);
            result.linearTolerances.push_back(tolerance);
            if(!(trueResidual<=tolerance))
                throw std::runtime_error("SRCDFastStep: GMRES did not reach a relative residual of "+std::to_string(tolerance)
                                         +" in "+std::to_string(total)+" iterations");
            return x;
        };
        double error(std::numeric_limits<double>::infinity());
        if(start)
        {   // the warm start: the given field on the free nodes, the fixed values on the others
            for(int i=0;i<nodeCount;++i) if(!fixed[i]) for(int s=0;s<n;++s) c[static_cast<size_t>(i)*n+s]=(*start)[static_cast<size_t>(i)*n+s];
        }
        else
        {   // the start: -K c + g = 0 with the fixed values
            std::vector<double> c0(c), Kc;
            diffusionProduct(c0,Kc);
            std::vector<double> rhs(c.size());
            for(size_t i=0;i<c.size();++i) rhs[i]=sourceVector[i]-Kc[i];
            const SparseRow K(diffusionMatrix());
            const Vector x(linearSolve(K,gatherFree(rhs),o.linearTolerance(0,error),true));
            for(int r=0;r<freeNodes;++r) for(int s=0;s<n;++s) c[static_cast<size_t>(nodeOfFree[r])*n+s]=x[r*n+s];
        }
        std::vector<double> F, tangent, best(c);
        double bestError(std::numeric_limits<double>::infinity());
        while(error>o.tolerance)
        {
            if(result.iterations>=o.maxIterations)
            {
                c=best;
                break;
            }
            ++result.iterations;
            assemble(reaction,c,F,&tangent);
            const SparseRow J(tangentMatrix(tangent));
            const Vector rhs(-gatherFree(F));
            result.residualNorms.push_back(rhs.norm());
            const Vector delta(linearSolve(J,rhs,o.linearTolerance(result.iterations,error),false));
            std::vector<double> cNorm(n,0.0), dNorm(n,0.0);
            for(int r=0;r<freeNodes;++r) for(int s=0;s<n;++s)
            {
                c[static_cast<size_t>(nodeOfFree[r])*n+s]+=delta[r*n+s];
                dNorm[s]+=delta[r*n+s]*delta[r*n+s];
            }
            for(int i=0;i<nodeCount;++i) for(int s=0;s<n;++s) cNorm[s]+=c[static_cast<size_t>(i)*n+s]*c[static_cast<size_t>(i)*n+s];
            error=0.0;
            for(int s=0;s<n;++s) error=std::max(error,std::sqrt(dNorm[s])/(std::sqrt(cNorm[s])+1e-50));
            result.errors.push_back(error);
            if(error<bestError)
            {
                bestError=error;
                best=c;
            }
            if(!(error>o.tolerance)) result.converged=true;
        }
        assemble(reaction,c,F,nullptr);
        result.residualNorms.push_back(gatherFree(F).norm());
        if(!std::isnan(o.floor))
        {
            for(int i=0;i<nodeCount;++i) if(!fixed[i]) for(int s=0;s<n;++s)
            {
                double& v(c[static_cast<size_t>(i)*n+s]);
                if(v<o.floor) { v=o.floor; ++result.floored; }
            }
        }
        result.coarseFactorizations=M.coarseFactorizations();
        result.coarseLU=M.coarseLU();
        result.values=c;
        result.wallSeconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
        return result;
    }

    /*! The mobile kinetics as the fast step's reaction (manuscript sec:split, sec:fem; AIMMS's MobileKinetics): at a
     *  quadrature point the immobile entries (the state's entries after the mobile block) are interpolated from the
     *  element's ten nodes, the mobile entries are the point's concentrations, the consistency rule is applied
     *  (SRCDAdmissible), and the rate is the kernels' mobile right-hand side with the mobile block integrated, less the
     *  cascade production G epsilon f_m, which the problem carries as its constant source. The 4 x 4 Jacobian is
     *  exact: the same function on ForwardDual<4> with the mobile entries seeded.
     */
    class SRCDMobileReaction : public SRCDFastStepReaction
    {
    public:
        static constexpr int N=SRCDState::size;
        static constexpr int S=SRCDSpecies::size;
        typedef ad::ForwardDual<S> Dual;

        SRCDMobileReaction(const SRCDReactionDiffusion& problem,const std::vector<std::array<double,N>>& nodalState,
                           const SRCDKineticInputs& inputs,const SRCDKineticConditions& conditions,
                           const SRCDKineticOptions& options) :
        /* init */ p(problem), state(nodalState), in(inputs), cond(conditions), opt(options)
        {
            if(static_cast<int>(state.size())!=p.nodeCount) throw std::invalid_argument("SRCDMobileReaction: one state per node");
            if(opt.mobileBlockFrozen) throw std::invalid_argument("SRCDMobileReaction: the fast step integrates the mobile block");
            cond.check(in);
            production_=production(in,cond,opt);
        }

        int species() const override { return S; }
        const std::array<double,S>& production() const { return production_; }

        //! G epsilon f_m: the mobile rate at a defect-free state (rho_N at its grown-in density) at G, less the same at G = 0.
        static std::array<double,S> production(const SRCDKineticInputs& in,const SRCDKineticConditions& cond,const SRCDKineticOptions& opt)
        {
            std::array<double,N> z{};
            z[SRCDState::index("rho_N")]=in.grownInDensityAt(cond.temperature);
            SRCDKineticConditions still(cond);
            still.displacementRate=0.0;
            std::array<double,N> with{}, without{};
            SRCDRightHandSide::evaluate<double>(z.data(),with.data(),in,cond,opt);
            SRCDRightHandSide::evaluate<double>(z.data(),without.data(),in,still,opt);
            std::array<double,S> g{};
            for(int m=0;m<S;++m) g[m]=with[mobile+m]-without[mobile+m];
            return g;
        }

        //! The fixed values of eq:bc: c_v the thermal vacancy fraction (with the thermal emission), the rest zero.
        static std::array<double,S> dirichletValues(const SRCDKineticInputs& in,const SRCDKineticConditions& cond,const SRCDKineticOptions& opt)
        {
            std::array<double,S> v{};
            if(opt.thermalEmission) v[SRCDSpecies::index("v")]=SRCDTransport::equilibriumVacancyFraction(in.formationEnergyVacancy,cond.temperature);
            return v;
        }

        //! The crystal-frame tensor of each species (eq:Dtensor).
        static std::vector<Eigen::Matrix3d> tensors(const SRCDKineticInputs& in,const double& T)
        {
            std::vector<Eigen::Matrix3d> D;
            for(int m=0;m<S;++m) D.push_back(SRCDTransport::crystalTensor(in.d0,in.migrationEnergy[m],in.migrationSplit[m],T));
            return D;
        }

        void evaluate(const int& element,const int& point,const double*,const double* c,double* rate,double* jacobian) const override
        {
            const SRCDReactionDiffusion::Element& e(p.elements[element]);
            std::array<double,N> y{};
            for(int k=mobile+S;k<N;++k)
            {
                double value(0.0);
                for(int a=0;a<10;++a) value+=e.N[point][a]*state[e.nodes[a]][k];
                y[k]=value;
            }
            for(int m=0;m<S;++m) y[mobile+m]=c[m];
            std::array<double,N> z{};
            SRCDAdmissible::admissible(y.data(),z.data());
            std::array<double,N> f{};
            SRCDRightHandSide::evaluate<double>(z.data(),f.data(),in,cond,opt);
            for(int m=0;m<S;++m) rate[m]=f[mobile+m]-production_[m];
            if(!jacobian) return;
            std::array<Dual,N> x, g;
            for(int i=0;i<N;++i) x[i]=Dual(z[i]);
            for(int m=0;m<S;++m) x[mobile+m]=Dual::variable(z[mobile+m],static_cast<std::size_t>(m));
            SRCDRightHandSide::evaluate<Dual>(x.data(),g.data(),in,cond,opt);
            for(int s=0;s<S;++s) for(int t=0;t<S;++t) jacobian[s*S+t]=g[mobile+s].derivative(static_cast<std::size_t>(t));
        }

    private:
        static constexpr int mobile=SRCDState::blocks[SRCDState::mobileSpecies].first;
        const SRCDReactionDiffusion& p;
        std::vector<std::array<double,N>> state;
        SRCDKineticInputs in;
        SRCDKineticConditions cond;
        SRCDKineticOptions opt;
        std::array<double,S> production_{};
    };
}
#endif
