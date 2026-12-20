/******************************************************************************
 *                 SOFA, Simulation Open-Framework Architecture                *
 *                    (c) 2021 INRIA, USTL, UJF, CNRS, MGH                     *
 *                                                                             *
 * This program is free software; you can redistribute it and/or modify it     *
 * under the terms of the GNU Lesser General Public License as published by    *
 * the Free Software Foundation; either version 2.1 of the License, or (at     *
 * your option) any later version.                                             *
 *                                                                             *
 * This program is distributed in the hope that it will be useful, but WITHOUT *
 * ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or       *
 * FITNESS FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License *
 * for more details.                                                           *
 *                                                                             *
 * You should have received a copy of the GNU Lesser General Public License    *
 * along with this program. If not, see <http://www.gnu.org/licenses/>.        *
 *******************************************************************************
 * Contact information: contact@sofa-framework.org                             *
 ******************************************************************************/
#include "Binding_HookeSeratMapping.h"

#include <Cosserat/mapping/CosseratGeometryMapping.h>
#include <Cosserat/mapping/Strain2FramesCosseratMapping.h>
#include <SofaPython3/PythonFactory.h>
#include <SofaPython3/Sofa/Core/Binding_Base.h>
#include <SofaPython3/Sofa/Core/Binding_BaseContext.h>
#include <pybind11/stl.h>

namespace py {
using namespace pybind11;
}

using namespace sofa::core::objectmodel;
using namespace Cosserat::mapping;

namespace sofapython3 {

void moduleAddHookeSeratMapping(py::module& m) {
    using namespace sofa::defaulttype;

    py::class_<SectionInfo>(m, "SectionInfo")
        .def(py::init<>())  // Add other constructors as needed
        .def_property("length", &SectionInfo::getLength, &SectionInfo::setLength)
        .def("getStrainsVec", &SectionInfo::getStrainsVec,
             py::return_value_policy::reference_internal);

    py::class_<FrameInfo>(m, "FrameInfo")
        .def(py::init<>())  // Add other constructors as needed
        .def_property("length", &FrameInfo::getLength, &FrameInfo::setLength)
        .def_property("kappa", &FrameInfo::getKappa, &FrameInfo::setKappa)
        .def_property("transformation", &FrameInfo::getTransformation,
                      &FrameInfo::setTransformation);

    // Explicit instantiation for Vec3Types
    using Strain2FramesCosseratMapping =
        Strain2FramesCosseratMapping<Vec3Types, Rigid3Types, Rigid3Types>;
    // The Python base must be a type pybind11 knows: CosseratGeometryMapping has no binding,
    // and naming it here made every import of this module fail.
    py::class_<Strain2FramesCosseratMapping, sofa::core::objectmodel::BaseObject,
               py_shared_ptr<Strain2FramesCosseratMapping>>
        c3(m, "HookeSeratDiscretMapping3");

    PythonFactory::registerType<Strain2FramesCosseratMapping>(
        [](sofa::core::objectmodel::Base* object) {
            return py::cast(dynamic_cast<Strain2FramesCosseratMapping*>(object));
        });

    // Vec6 instantiation is currently disabled (not instantiated in HookeSeratDiscretMapping.cpp)
    // using HookeSeratDiscretMapping6 = HookeSeratDiscretMapping<Vec6Types, Rigid3Types,
    // Rigid3Types>; py::class_<HookeSeratDiscretMapping6, CosseratGeometryMapping<Vec6Types,
    // Rigid3Types, Rigid3Types>, py_shared_ptr<HookeSeratDiscretMapping6>> c6(m,
    // "HookeSeratDiscretMapping6");

    // PythonFactory::registerType<HookeSeratDiscretMapping6>(
    //     [](sofa::core::objectmodel::Base *object) {
    //         return py::cast(dynamic_cast<HookeSeratDiscretMapping6 *>(object));
    //     });
}

}  // namespace sofapython3
