#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
#include <cfloat>
#include <Kokkos_Core.hpp>
#endif
#include <FMM/FMMContext.h>
#include <FMM/LatticeBoxTree.h>
#include <TextFileParser.h>
#include <filesystem>
#include <sstream>
#include <stdexcept>
#include <cmath>
#include <iostream>
#include <limits>
namespace model
{
    namespace
    {
        double setting(const std::string& file,const std::string& name,double fallback)
        {
            const auto values=TextFileParser(file).readStringVector(name);
            if(values.empty()) {
    return fallback;
  }
  double value;std::string extra;std::istringstream stream(values.front().first);
            if(values.size()!=1||!(stream>>value)||(stream>>extra)||!std::isfinite(value)) {
    throw std::invalid_argument("Invalid FMM setting: "+name);
  }
  return value;
        }
        bool svdEnabled(const std::string& file)
        {
            const double v=setting(file,"fmmM2LUseSVD",0);
            if(v!=0 && v!=1) { throw std::invalid_argument("fmmM2LUseSVD must be 0 or 1"); }
            return v!=0;
        }
        double svdTolerance(const std::string& file)
        {
            const double v=setting(file,"fmmM2LSVDTolerance",1.e-6);
            if(v<=0 || v>=1) { throw std::invalid_argument("fmmM2LSVDTolerance must be between 0 and 1"); }
            return v;
        }
        std::size_t cacheBytes(const std::string& file)
        {
            const double value=setting(file,"fmmTranslationCacheMiB",1024);
            constexpr std::size_t MiB=1024u*1024u;
            if(value<0 || std::floor(value)!=value ||
               static_cast<long double>(value)>std::numeric_limits<std::size_t>::max()/MiB)
            {
                throw std::invalid_argument("fmmTranslationCacheMiB must be a nonnegative integer representable in bytes");
            }
            return static_cast<std::size_t>(value)*MiB;
        }
        int order(const std::string& file)
        {const auto value=setting(file,"fmmInterpolationOrder",4);if(value<2||value>6||std::floor(value)!=value) {
    throw std::invalid_argument("fmmInterpolationOrder must be an integer 2..6");
  }
  return static_cast<int>(value);}
        MultipoleMode readMode(const std::string& file)
        {
            if(file.empty() || !std::filesystem::exists(file))
            {
                throw std::runtime_error("Required fmmTreeDepth input file is missing: " + file);
            }
            TextFileParser parser(file);
            if(!parser.readStringVector("masterFMM").empty()) {
    throw std::invalid_argument("Replace masterFMM with multipoleMode=none or multipoleMode=ewaldFMM");
  }
  for(const auto* key:{"fmmCoreWidth","fmmScreenWidth","fmmEwaldWidth","fmmShortCutoff","fmmBoxWidthFactor","ewaldWidthFactor","fmmSourcePointsPerLength","climbPreconditionerCutoff"}) {
    if(!parser.readStringVector(key).empty()) {
      throw std::invalid_argument(std::string("DD-specific setting ")+key+" does not belong in DefectiveCrystal.txt; use DD.txt: coreSize, ewaldWidthFactor");
    }
  }
  const auto values=parser.readStringVector("multipoleMode");
            if(values.empty()) {
    return MultipoleMode::none;
  }
  std::string value,extra;std::istringstream stream(values.front().first);
            if(values.size()!=1||!(stream>>value)||(stream>>extra)) {
    throw std::invalid_argument("multipoleMode must be none, ewaldFMM, or FMM");
  }
  if(value=="none") {
    return MultipoleMode::none;
  }
  if(value=="ewaldFMM") {
    return MultipoleMode::ewaldFMM;
  }
  if(value=="FMM") {
    return MultipoleMode::FMM;
  }
  throw std::invalid_argument("Unknown multipoleMode: "+value+"; expected none, ewaldFMM, or FMM");
        }
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
        struct Runtime
        {
            bool owned=false;
            Runtime(){if(Kokkos::is_finalized()) {
      throw std::logic_error("Kokkos was already finalized");
    }
    if(!Kokkos::is_initialized()){Kokkos::initialize();owned=true;}}
            ~Runtime(){if(owned&&Kokkos::is_initialized()&&!Kokkos::is_finalized()) {
      Kokkos::finalize();
    }
  }
        };
        std::shared_ptr<void> runtime()
        {static auto owner=std::make_shared<Runtime>();if(Kokkos::is_finalized()) {
    throw std::logic_error("Kokkos was finalized");
  }
  return owner;}
#endif

        template<int dim>
        unsigned readFmmTreeDepth(const std::string& file)
        {
            if(file.empty() || !std::filesystem::exists(file))
            {
                throw std::runtime_error("Required fmmTreeDepth input file is missing: " + file);
            }
            TextFileParser parser(file);
            const auto values = parser.readStringVector("fmmTreeDepth");
            if(values.empty())
            {
                throw std::runtime_error("Required fmmTreeDepth is missing in " + file);
            }
            long long depth = -1;
            std::string extra;
            std::istringstream stream(values.front().first);
            if(values.size() != 1 || !(stream >> depth) || (stream >> extra) ||
               depth < 0 || depth > BoxTree<dim>::maxDepth)
            {
                throw std::runtime_error("fmmTreeDepth in " + file +
                    " must be a single integer between 0 and " + std::to_string(BoxTree<dim>::maxDepth));
            }
            return static_cast<unsigned>(depth);
        }
    }


    template<int dim>
    FMMContext<dim>::FMMContext(const Vector& lower, const Vector& upper, const std::string& inputFile,
        const Eigen::Matrix<double,dim,Eigen::Dynamic>& periodicBasis,const std::map<std::size_t,Vector>& points)
        : multipoleMode(readMode(inputFile)),
          interpolationOrder(usesFMM()?order(inputFile):4),
          m2lUseSVD(svdEnabled(inputFile)),
          m2lSVDTolerance(svdTolerance(inputFile)),
          translationCacheBytes(cacheBytes(inputFile)),
          fmmTreeDepth(readFmmTreeDepth<dim>(inputFile)),
          boxTree(makeLatticeBoxTree<dim>(lower,upper,fmmTreeDepth,periodicBasis,points))
    {
        if(usesFMM())
        {
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
            manager->keepRuntimeAlive(runtime());
#else
            throw std::runtime_error("FMM modes require a Kokkos-enabled build; set multipoleMode=none for analytical segments");
#endif
        }
        std::cout<<"multipoleMode="<<(usesEwaldFMM()?"ewaldFMM":(usesFMM()?"FMM":"none"))<<(usesFMM()?" (multipole stress and climb)":" (analytical segment stress and climb)")<<std::endl;
    }
    template struct FMMContext<1>;
    template struct FMMContext<2>;
    template struct FMMContext<3>;
}
