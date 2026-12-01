#ifndef model_FrankLoopSphereExclusion_H_
#define model_FrankLoopSphereExclusion_H_

#include <Eigen/Dense>
#include <vector>
#include <cmath>

namespace model
{
    // Physical centers and radii in b; retained for the lifetime of a generator.
    struct FrankLoopSphereExclusion
    {
        struct Sphere
        {
            Eigen::Vector3d center;
            double radius;
        };
        std::vector<Sphere> spheres;

        bool overlaps(const Eigen::Vector3d& center, const double radius,
                      const Eigen::Matrix<double,3,Eigen::Dynamic>& basis) const
        {
            const Eigen::Index n=basis.cols();
            Eigen::MatrixXd inverse;
            if(n>0)
            {
                inverse=basis.completeOrthogonalDecomposition().pseudoInverse();
            }
            for(const auto& sphere : spheres)
            {
                const Eigen::Vector3d delta=center-sphere.center;
                const double separation=radius+sphere.radius;
                if(delta.squaredNorm()<separation*separation)
                {
                    return true;
                }
                if(n==0)
                {
                    continue;
                }
                // Bound every lattice image that could intersect the sphere.
                // Unlike rounding fractional coordinates, this also handles skew cells.
                const Eigen::VectorXd fractional=inverse*delta;
                Eigen::Vector3i lo=Eigen::Vector3i::Zero();
                Eigen::Vector3i hi=Eigen::Vector3i::Zero();
                for(Eigen::Index j=0;j<n;++j)
                {
                    const double extent=inverse.row(j).norm()*separation;
                    lo(j)=static_cast<int>(std::ceil(fractional(j)-extent));
                    hi(j)=static_cast<int>(std::floor(fractional(j)+extent));
                }
                for(int i=lo(0);i<=hi(0);++i)
                {
                    for(int j=lo(1);j<=hi(1);++j)
                    {
                        for(int k=lo(2);k<=hi(2);++k)
                        {
                            const Eigen::Vector3d image(i,j,k);
                            if((delta-basis*image.head(n)).squaredNorm()<separation*separation)
                            {
                                return true;
                            }
                        }
                    }
                }
            }
            return false;
        }
    };
}
#endif
