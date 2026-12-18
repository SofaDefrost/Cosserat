#pragma once

#include <cassert>
#include <cstddef>
#include <functional>
#include <vector>

#include <Cosserat/utils/strain.h>
#include <liegroups/LieGroupIntegrator.h>
#include <liegroups/SE3.h>

namespace sofa::component::cosserat::utils
{

/**
 * @brief Adapt raw Cosserat strain fields to SE3 geometric integration.
 *
 * Every method converts each raw strain sample to an algebra tangent before
 * delegating to LieGroupIntegrator.
 */
template<typename _Scalar>
class CosseratSE3Integrator {
   public:
    using Scalar = _Scalar;
    using GroupType = sofa::component::cosserat::liegroups::SE3<Scalar>;
    using TangentVector = typename GroupType::TangentVector;
    using GenericIntegrator = sofa::component::cosserat::liegroups::LieGroupIntegrator<GroupType>;
    using Method = typename GenericIntegrator::Method;
    using StrainField = std::function<TangentVector(Scalar)>;

    /**
     * @brief First-order step on a raw Cosserat strain field.
     */
    template<typename Field>
    [[nodiscard]] static GroupType integrateEuler(const GroupType& initialGroup,
                                                  Field&& strainField, Scalar s0, Scalar ds)
    {
        const auto tangentField = [&strainField](Scalar s)
        {
            return toCosseratTangent(TangentVector(strainField(s)));
        };
        return GenericIntegrator::integrateEuler(initialGroup, tangentField, s0, ds);
    }

    /**
     * @brief Second-order midpoint step on a raw Cosserat strain field.
     */
    template<typename Field>
    [[nodiscard]] static GroupType integrateMidpoint(const GroupType& initialGroup,
                                                     Field&& strainField, Scalar s0, Scalar ds)
    {
        const auto tangentField = [&strainField](Scalar s)
        {
            return toCosseratTangent(TangentVector(strainField(s)));
        };
        return GenericIntegrator::integrateMidpoint(initialGroup, tangentField, s0, ds);
    }

    /**
     * @brief Fourth-order RKMK4 step on a raw Cosserat strain field.
     *
     * The nominal stretch is included in every stage tangent, including the
     * stages used by the Lie bracket.
     */
    template<typename Field>
    [[nodiscard]] static GroupType integrateRKMK4(const GroupType& initialGroup,
                                                  Field&& strainField, Scalar s0, Scalar ds)
    {
        const auto tangentField = [&strainField](Scalar s)
        {
            return toCosseratTangent(TangentVector(strainField(s)));
        };
        return GenericIntegrator::integrateRKMK4(initialGroup, tangentField, s0, ds);
    }

    /**
     * @brief Integrate a raw Cosserat strain field using uniform steps.
     *
     * @pre stepCount must be strictly positive.
     */
    template<typename Field>
    [[nodiscard]] static GroupType integrate(const GroupType& initialGroup, Field&& strainField,
                                             Scalar s0, Scalar length, int stepCount = 1,
                                             Method method = Method::RKMK4)
    {
        assert(stepCount > 0);
        const Scalar ds = length / Scalar(stepCount);
        GroupType group = initialGroup;

        for (int i = 0; i < stepCount; ++i)
        {
            const Scalar s = s0 + Scalar(i) * ds;
            group = integrateStep(group, strainField, s, ds, method);
        }
        return group;
    }

    /**
     * @brief Integrate and return the initial pose and every step boundary.
     *
     * @pre stepCount must be strictly positive.
     */
    template<typename Field>
    [[nodiscard]] static std::vector<GroupType> integratePath(const GroupType& initialGroup,
                                                              Field&& strainField, Scalar s0,
                                                              Scalar length, int stepCount = 1,
                                                              Method method = Method::RKMK4)
    {
        assert(stepCount > 0);
        const Scalar ds = length / Scalar(stepCount);
        GroupType group = initialGroup;
        std::vector<GroupType> path;
        path.reserve(static_cast<std::size_t>(stepCount + 1));
        path.push_back(group);

        for (int i = 0; i < stepCount; ++i)
        {
            const Scalar s = s0 + Scalar(i) * ds;
            group = integrateStep(group, strainField, s, ds, method);
            path.push_back(group);
        }
        return path;
    }

   private:
    template<typename Field>
    [[nodiscard]] static GroupType integrateStep(const GroupType& initialGroup,
                                                 Field& strainField, Scalar s0, Scalar ds,
                                                 Method method)
    {
        switch (method)
        {
            case Method::Euler:
                return integrateEuler(initialGroup, strainField, s0, ds);
            case Method::Midpoint:
                return integrateMidpoint(initialGroup, strainField, s0, ds);
            case Method::RKMK4:
            default:
                return integrateRKMK4(initialGroup, strainField, s0, ds);
        }
    }
};

}  // namespace sofa::component::cosserat::utils
