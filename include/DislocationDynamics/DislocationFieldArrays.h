/* This file is part of MoDELib, distributed under GNU GPL v2. */
#ifndef model_DislocationFieldArrays_H_
#define model_DislocationFieldArrays_H_
#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>
namespace model
{
    // Evaluation targets and stress results; source geometry consists of segments.
    template<int components>
    struct DislocationComponentArrays
    {
        std::array<std::vector<double>,components> values;
        void reserve(std::size_t n)
        {
            for(auto& component : values)
            {
                if(n>component.capacity())
                {
                    component.reserve(std::max(n,component.capacity()*2));
                }
            }
        }
        void clear()
        {
            for(auto& component : values)
            {
                component.clear();
            }
        }
        void append(const std::array<double,components>& value)
        {
            for(int i=0;i<components;++i)
            {
                values[i].push_back(value[i]);
            }
        }
    };

    template<int dim>
    struct DislocationTargetArrays
    {
        DislocationComponentArrays<dim> positions;
        std::size_t size() const { return positions.values[0].size(); }
    };

    template<int dim>
    struct DislocationStressArrays
    {
        // Full row-major tensor; no assumptions about a backend's packing.
        DislocationComponentArrays<dim*dim> stresses;
        void reset(std::size_t count)
        {
            for(auto& component : stresses.values)
            {
                component.assign(count,0.0);
            }
        }
    };

}
#endif
