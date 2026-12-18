#pragma once

#include <cassert>
#include <concepts>
#include <cstddef>
#include <vector>

namespace sofa::component::cosserat::liegroups {

namespace detail {

template<typename Group>
concept IntegratorGroup = requires(const Group& group,
                                   const typename Group::TangentVector& tangent) {
    typename Group::Scalar;
    typename Group::TangentVector;
    { Group::exp(tangent) } -> std::same_as<Group>;
    { group.compose(group) } -> std::same_as<Group>;
};

template<typename Group>
concept IntegratorBracketGroup = IntegratorGroup<Group> && requires(
    const typename Group::TangentVector& first,
    const typename Group::TangentVector& second) {
    { Group::lieBracket(first, second) } -> std::same_as<typename Group::TangentVector>;
};

}  // namespace detail

/**
 * @brief Geometric integrators for right-invariant ODEs on a Lie group.
 *
 * The tangent field returns elements of the group algebra directly. No
 * application-specific strain convention is applied by this class.
 *
 * @tparam Group Lie group providing exp() and compose().
 */
template<detail::IntegratorGroup Group>
class LieGroupIntegrator {
   public:
    using Scalar = typename Group::Scalar;
    using TangentVector = typename Group::TangentVector;

    enum class Method {
        Euler,
        Midpoint,
        RKMK4
    };

    /**
     * @brief First-order exponential Euler step.
     *
     * @param initialGroup Group element at s0.
     * @param tangentField Callable returning the algebra tangent at a given arc length.
     * @param s0 Initial arc length.
     * @param ds Step size.
     */
    template<typename Field>
    [[nodiscard]] static Group integrateEuler(const Group& initialGroup, Field&& tangentField,
                                              Scalar s0, Scalar ds)
    {
        const TangentVector k1 = tangentField(s0);
        return initialGroup.compose(Group::exp(ds * k1));
    }

    /**
     * @brief Second-order midpoint step.
     *
     * @param initialGroup Group element at s0.
     * @param tangentField Callable returning the algebra tangent at a given arc length.
     * @param s0 Initial arc length.
     * @param ds Step size.
     */
    template<typename Field>
    [[nodiscard]] static Group integrateMidpoint(const Group& initialGroup, Field&& tangentField,
                                                 Scalar s0, Scalar ds)
    {
        const Scalar two = Scalar(2);
        const TangentVector midpointTangent = tangentField(s0 + ds / two);
        return initialGroup.compose(Group::exp(ds * midpointTangent));
    }

    /**
     * @brief Fourth-order Runge-Kutta-Munthe-Kaas step.
     *
     * The commutator is evaluated with the Lie bracket of Group. This method
     * is available only when Group provides that operation. The field depends
     * only on arc length, not on the current group state; for this right-invariant
     * ODE the local error is O(ds^5) and the global error is O(ds^4). State-dependent
     * fields require additional stage states and dexp corrections and are not supported.
     *
     * @param initialGroup Group element at s0.
     * @param tangentField Callable returning the algebra tangent at a given arc length.
     * @param s0 Initial arc length.
     * @param ds Step size.
     */
    template<typename Field>
        requires detail::IntegratorBracketGroup<Group>
    [[nodiscard]] static Group integrateRKMK4(const Group& initialGroup, Field&& tangentField,
                                              Scalar s0, Scalar ds)
    {
        const Scalar two = Scalar(2);
        const Scalar six = Scalar(6);
        const Scalar twelve = Scalar(12);
        const Scalar halfStep = ds / two;

        const TangentVector k1 = tangentField(s0);
        const TangentVector k2 = tangentField(s0 + halfStep);
        const TangentVector k3 = tangentField(s0 + halfStep);
        const TangentVector k4 = tangentField(s0 + ds);

        const TangentVector average =
            ds * (k1 + two * k2 + two * k3 + k4) / six;
        const TangentVector commutator =
            (ds * ds / twelve) * Group::lieBracket(k1, k4);
        const TangentVector sigma = average + commutator;

        return initialGroup.compose(Group::exp(sigma));
    }

    /**
     * @brief Integrate over a length using uniform steps.
     *
     * @pre stepCount must be strictly positive.
     */
    template<typename Field>
        requires detail::IntegratorBracketGroup<Group>
    [[nodiscard]] static Group integrate(const Group& initialGroup, Field&& tangentField,
                                         Scalar s0, Scalar length, int stepCount = 1,
                                         Method method = Method::RKMK4)
    {
        assert(stepCount > 0);
        const Scalar ds = length / Scalar(stepCount);
        Group group = initialGroup;

        for (int i = 0; i < stepCount; ++i)
        {
            const Scalar s = s0 + Scalar(i) * ds;
            group = integrateStep(group, tangentField, s, ds, method);
        }
        return group;
    }

    /**
     * @brief Integrate and return the initial group element and every step boundary.
     *
     * @pre stepCount must be strictly positive.
     */
    template<typename Field>
        requires detail::IntegratorBracketGroup<Group>
    [[nodiscard]] static std::vector<Group> integratePath(const Group& initialGroup,
                                                          Field&& tangentField, Scalar s0,
                                                          Scalar length, int stepCount = 1,
                                                          Method method = Method::RKMK4)
    {
        assert(stepCount > 0);
        const Scalar ds = length / Scalar(stepCount);
        Group group = initialGroup;
        std::vector<Group> path;
        path.reserve(static_cast<std::size_t>(stepCount + 1));
        path.push_back(group);

        for (int i = 0; i < stepCount; ++i)
        {
            const Scalar s = s0 + Scalar(i) * ds;
            group = integrateStep(group, tangentField, s, ds, method);
            path.push_back(group);
        }
        return path;
    }

   private:
    template<typename Field>
        requires detail::IntegratorBracketGroup<Group>
    [[nodiscard]] static Group integrateStep(const Group& initialGroup, Field& tangentField,
                                             Scalar s0, Scalar ds, Method method)
    {
        switch (method)
        {
            case Method::Euler:
                return integrateEuler(initialGroup, tangentField, s0, ds);
            case Method::Midpoint:
                return integrateMidpoint(initialGroup, tangentField, s0, ds);
            case Method::RKMK4:
            default:
                return integrateRKMK4(initialGroup, tangentField, s0, ds);
        }
    }
};

}  // namespace sofa::component::cosserat::liegroups
