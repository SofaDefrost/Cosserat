# AGENTS.md - Cosserat Plugin Quick Guide

This guide contains high-signal, repo-specific instructions for working on the Cosserat plugin for SOFA (1D rods, cables and needles using Cosserat beam theory), focusing on non-obvious conventions, required commands, and architectural quirks.

## ⚙️ Core Development Commands

Cosserat is not built on its own: it is built as a SOFA plugin, inside a SOFA build tree (through SOFA's external directories / `PLUGIN_COSSERAT`, or with `CMAKE_PREFIX_PATH` pointing to an installed SOFA, as the CI does).

Relevant CMake options:
*   **`COSSERAT_BUILD_TESTS`** (default: ON when `SOFA_BUILD_TESTS` is ON): builds `Cosserat_tests`.
*   **`COSSERAT_BUILD_EXAMPLES`** (default: OFF): builds the C++ examples in `examples/`.
*   **`COSSERAT_WITH_AUTODIFF`** (default: OFF): enables automatic differentiation support.
*   Google Benchmark, if found, enables the benchmarks in `tests/benchmarks`.

Required dependencies: SofaPython3 (the Python bindings in `python/Binding` are always built) and the bundled `liegroups` library (`extlibs/liegroups`). STLIB, SoftRobots and Sofa.GL are optional, but many Python examples need STLIB.

### 🛠️ Building and Testing
Run from the SOFA build directory:
*   **Build the plugin:** `cmake --build . --target Cosserat --parallel`
*   **Build the C++ tests:** `cmake --build . --target Cosserat_tests --parallel`
*   **Build the Lie group tests:** `cmake --build . --target liegroups_tests --parallel`
*   **Run the C++ tests:** `bin/Cosserat_tests` (or `ctest -R Cosserat --output-on-failure`)
*   **Run the Python tests:** `python tests/run_python_tests.py` (see `tests/README_Python_Tests.md`)
*   **Format code:** `clang-format -i <file.cpp>` (style in `.clang-format`, Google-based)

### Execute SOFA
*  **Execute a scene offscreen without automatic loading of plugins:** `runSofa.exe -l SofaGLFW,SofaPython3,Cosserat -g glfw --offscreen --noautoload <scene.py>`

## 🗂️ Repository Layout

| Path | Content |
|------|---------|
| `src/Cosserat` | SOFA components: `mapping`, `forcefield`, `constraint`, `engine`, `controller` |
| `extlibs/liegroups` | Lie group library (`SO2`, `SO3`, `SE2`, `SE3`, `SE23`, `SGal3`, `Bundle`), its tests and Python bindings |
| `python/Binding` | SofaPython3 bindings of the plugin |
| `python/cosserat` | Python helper package for scenes |
| `tests` | C++ unit/integration tests (`Cosserat_tests`), Python tests, benchmarks |
| `tutorials`, `examples` | Tutorial and example scenes |

Note: some documents (e.g. `README.md`) still refer to `src/liegroups`; the library now lives in `extlibs/liegroups`.

## 🧱 Coding Conventions (Must Follow)

These conventions follow SOFA's and deviate from standard C++ practice. They are critical for correct compilation, serialization, or integration with the GUI/runtime.

### Adding Files and Components
*   **CMake lists:** Every new header (`.h`/`.inl`) and source file must be added explicitly to `HEADER_FILES`/`SOURCE_FILES` in the root `CMakeLists.txt` (there is no globbing). New tests go in `tests/CMakeLists.txt`.
*   **Registration:** New components must be registered in `registerObjects()` (`src/Cosserat/initCosserat.cpp`).
*   **Namespaces:** Code lives in `Cosserat::<category>` (e.g. `Cosserat::mapping`).
*   **Lie group math:** Use the `liegroups` types (`SO3`, `SE3`, ...) instead of re-implementing exponential/log maps, adjoints or Jacobians. The strain convention is documented in `extlibs/liegroups/docs/STRAIN_CONVENTION.md`.

### Naming Prefixes
Use mandatory prefixes when declaring member variables to distinguish purpose:
*   **Data members (Persistent State):** Must use `d_` prefix (e.g., `d_showObject`). Use `Data<T>` wrapper for serialization.
*   **Link members (Inter-component links):** Must use `l_` prefix (e.g., `l_topology`). Use explicit `SingleLink` types.
*   **Other private members:** Use `m_` prefix (e.g., `m_isInitialized`).

### State and Data Handling
*   **Persistent State:** All data that must survive sessions or be viewable in the GUI *must* be wrapped in `Data<T>`.
*   **Vector Types:** Prefer `sofa::type::vector` over standard `std::vector`.
*   **Graph Traversal:** Use explicit `SingleLink` types (`l_...`) for component connectivity; avoid general graph traversal methods like `getContext()` when possible.

### Python Scenes (SofaPython3)
*   **Child Nodes:** Create child nodes with a `with` block, so that the indentation shows the scene graph. Do not assign the result of `addChild` to a variable. Many existing scenes do not follow this yet; follow it in new or modified code.
    ```python
    with node.addChild("child") as child_node:
        child_node.addObject("MechanicalObject", template="Vec3")
    ```

### Commit Messages
Adhere to the format: `[MODULE_NAME] ACTION message`, where `MODULE_NAME` is the part of the plugin that is changed (e.g. `mapping`, `forcefield`, `constraint`, `liegroups`, `python`, `tests`, or `all`).
Actions allowed: `ADD`, `REMOVE`, `FIX`, `CLEAN`, `REVERT`.
Example: `[forcefield] ADD test for Rayleigh damping in BeamHookeLawForceField`
Never add trailer "Co-author by..."
