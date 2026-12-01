#include <FMM/KokkosFMMInteraction.h>
#include <FMM/HelmholtzDiffusionKernel.h>
#include <FMM/CaiStressKernelFamily.h>
#include <iostream>
using namespace model;
void require(bool condition,const char* message)
{
    if(!condition) { throw std::runtime_error(message); }
}
template<class Family> void exercise(const Family& family)
{
    using Interaction=KokkosFMMInteraction<Family>;
    using View=typename Interaction::View;
    Kokkos::DefaultExecutionSpace ex;
    typename Interaction::Positions points;
    for(int z=0;z<4;++z) { for(int y=0;y<4;++y) { for(int x=0;x<4;++x)
    {
        points[0].push_back((x+.4)/4);points[1].push_back((y+.45)/4);points[2].push_back((z+.55)/4);
    } } }
    View q("q",64,Family::sourceComponents),out("out",64,Family::fieldComponents);
    auto host=Kokkos::create_mirror(q);
    for(int i=0;i<64;++i) { for(int j=0;j<Family::sourceComponents;++j) { host(i,j)=std::sin(i+2*j+.3); } }
    Kokkos::deep_copy(q,host);
    auto tree=std::make_shared<BoxTree<3>>(Eigen::Vector3d::Zero(),Eigen::Vector3d::Ones(),2);
    auto f=std::make_shared<Family>(family);
    FMMInteractionOptions options; options.interpolationOrder=4;options.m2lSVDTolerance=1.e-7;
    Eigen::MatrixXd reference(64,Family::fieldComponents),compressed;
    std::size_t densePairs=0,denseCompact=0;
    FMMTranslationCache::clear();
    {
        Interaction plan(f,ex,tree,points,points,options); plan.evaluate(q,out);
        require(plan.translationCacheBytes()+plan.groupedMatrixBytes()<=options.translationCacheBytes,"Actual translation storage exceeded budget");
        if(!options.m2lUseSVD) { densePairs=plan.groupedPairCount();denseCompact=plan.translationCacheBytes(); }
        else
        {
            require(plan.groupedPairCount()>=densePairs,"Compression reduced grouped coverage");
            require(plan.translationCacheBytes()<=denseCompact,"Compressed grouping retained redundant coefficients");
        }
        auto h=Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),out);
        for(int i=0;i<64;++i) { for(int j=0;j<Family::fieldComponents;++j) { reference(i,j)=h(i,j); } }
    }
    options.m2lUseSVD=true;
    {
        Interaction plan(f,ex,tree,points,points,options); plan.evaluate(q,out);
        require(plan.translationCacheBytes()+plan.groupedMatrixBytes()<=options.translationCacheBytes,"Actual translation storage exceeded budget");
        if(!options.m2lUseSVD) { densePairs=plan.groupedPairCount();denseCompact=plan.translationCacheBytes(); }
        else
        {
            require(plan.groupedPairCount()>=densePairs,"Compression reduced grouped coverage");
            require(plan.translationCacheBytes()<=denseCompact,"Compressed grouping retained redundant coefficients");
        }
        auto h=Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),out);
        compressed.resizeLike(reference);
        for(int i=0;i<64;++i) { for(int j=0;j<Family::fieldComponents;++j) { compressed(i,j)=h(i,j); } }
        require((compressed-reference).norm()/reference.norm()<1.e-5,"Compressed FMM field error");
    }
    const auto first=FMMTranslationCache::stats();
    std::cout<<typeid(Family).name()<<" entries="<<first.entries<<" compressed="<<first.compressedEntries<<std::endl;
    require(first.compressedEntries>0,"Physical FMM test did not exercise compressed translations");
    // New plan, translated root and translated geometry: same translation operators.
    for(auto& axis:points) { for(auto& value:axis) { value+=2; } }
    auto moved=std::make_shared<BoxTree<3>>(Eigen::Vector3d::Constant(2),Eigen::Vector3d::Constant(3),2);
    {
        Interaction plan(f,ex,moved,points,points,options);plan.evaluate(q,out);
        auto h=Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),out);
        double error=0;
        for(int i=0;i<64;++i) { for(int j=0;j<Family::fieldComponents;++j) { error+=std::pow(h(i,j)-compressed(i,j),2); } }
        require(std::sqrt(error)/compressed.norm()<1.e-12,"Root translation changed field");
    }
    const auto warm=FMMTranslationCache::stats();
    require(warm.misses==first.misses && warm.hits>first.hits,"Cache did not survive plan destruction/root translation");
    options.m2lSVDTolerance=1.e-5;
    {
        Interaction plan(f,ex,moved,points,points,options);plan.evaluate(q,out);
    }
    require(FMMTranslationCache::stats().misses>warm.misses,"Tolerance missing from cache key");
}
int main()
{
    try
    {
        Kokkos::ScopeGuard guard;
        Eigen::MatrixXd a(40,30);
        for(int i=0;i<a.rows();++i) { for(int j=0;j<a.cols();++j) { a(i,j)=std::sin(i*.1)*std::cos(j*.3)+.2*i*j; } }
        const auto factor=FMMTranslationCache::factor(a,1.e-8);
        require(factor.compressed(),"Low-rank matrix was not compressed");
        require((factor.left*factor.right-a).norm()/a.norm()<1.e-8,"SVD discarded-tail bound");
        require(!FMMTranslationCache::factor(Eigen::MatrixXd::Identity(30,30),1.e-8).compressed(),"Unhelpful compression accepted");
        // Rejected operators must not occupy retained storage or redo their
        // factorization on every plan rebuild with the same limited budget.
        FMMTranslationCache::clear();
        const FMMTranslationCache::Key key{std::type_index(typeid(double)),{42.0}};
        int builds=0;
        const auto build=[&]() { ++builds;FMMTranslationBlock b;b.dense=Eigen::MatrixXd::Identity(8,8);return b; };
        require(!FMMTranslationCache::get(key,build,8),"Oversized translation was retained");
        require(!FMMTranslationCache::get(key,build,8) && builds==1,"Rejected translation was rebuilt");
        require(FMMTranslationCache::stats().bytes==0,"Rejected translation consumed budget");
        require(bool(FMMTranslationCache::get(key,build,512)),"Larger budget did not admit translation");
        require(!FMMTranslationCache::get(key,build,8),"Cached operator bypassed smaller budget");
        FMMTranslationCache::erase(key);
        require(FMMTranslationCache::stats().bytes==0,"Obsolete coefficients were retained");
        exercise(CaiStressKernelFamily(1,.3,.03,.2));
        Eigen::Matrix3d D=Eigen::Vector3d(.3,1.,2.).asDiagonal();
        exercise(HelmholtzDiffusionFamily(D,.03,.2,CoreType::Cai,false));
        exercise(HelmholtzDiffusionFamily(D,.03,.2,CoreType::Helmholtz,true));
        std::cout<<"PASS: SVD accuracy, dense fallback, persistent stress/concentration caches and tolerance keys\n";
    }
    catch(const std::exception& e) { std::cerr<<e.what()<<'\n';return 1; }
}
