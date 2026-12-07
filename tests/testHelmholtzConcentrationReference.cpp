#include "HelmholtzConcentrationReference.h"
#include <iostream>
int main()
{
 Eigen::Matrix3d D;D<<2,.3,.1,.3,1,.2,.1,.2,3;
 HelmholtzConcentrationReference reference(D,2);
 Eigen::Vector3d p0(-2,1,0),p1(4,2,3);
 double worst=0;
 for(double u:{0.,.001,.25,.5,.999,1.,2.,100.})
 {
  for(double offset:{0.,1.e-8,.001,.1,1.,10.,150.})
  {
   Eigen::Vector3d x=p0+u*(p1-p0)+offset*Eigen::Vector3d(1,-2,1).normalized();
   auto a=reference.integrals(p0,p1,x),b=reference.integrals(p0,p1,x,2.e-14);
   worst=std::max(worst,(a-b).norm()/b.norm());
  }
 }
 std::cout<<"Independent reference tolerance refinement relative difference: "<<worst<<'\n';
 return worst<1.e-11?0:1;
}
