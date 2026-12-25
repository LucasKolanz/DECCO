# DECCO documentation style guide

A reader should be able to call a function correctly from its header and understand the numerical choices from its implementation. Write in the present tense. Start with what the operation does, then explain the assumptions that could change a simulation result.

## Where to write it

| Location | What belongs here |
| --- | --- |
| Header (`.hpp`) | The public interface, including physical meaning, valid inputs, outputs, ownership and side effects. Place the comment immediately above the declaration, before any `template` line. |
| Source (`.cpp`) | Implementation choices, numerical safeguards and the reasons for a particular order of operations. Use ordinary `//` comments inside functions. |
| Guides (`docs/`) | Workflows, file formats, derivations and verification procedures shared by several functions. Link to the relevant guide when a full explanation would obscure the interface. |

Keep one authoritative description per symbol. If a helper exists only in a source file, document it there. A short helper may need only one line.

## Files, namespaces and types

Start each first-party C++ file with a file block above the includes or header guard. Use the basename and describe the file's responsibility. For example, the following blocks belong in `json_io.hpp`, with the includes between them.

```text
/**
 * @file json_io.hpp
 * @brief Reading simulation input and applying optional settings.
 * @ingroup decco_utilities
 */
```

```text
/// @brief Reading simulation input and applying optional settings.
/// @ingroup decco_utilities
namespace json_io {
```

Define each module once with `@defgroup`. For example, `utilities/vec3.hpp` defines `decco_utilities`. Reuse the group's identifier with `@ingroup` in related files. Document a namespace at its main declaration.

For a class or struct, describe what it represents, what it owns and which invariants its methods preserve. Use `///<` for short member descriptions, as in `double radius; ///< Monomer radius [cm].` For a general-purpose vector, specify units and reference frame where the vector acquires physical meaning.

## Functions

Use `/** ... */` blocks with `@` commands. Start with a one-sentence `@brief`. Add only the entries a caller needs. Use `/// @brief` for a simple helper. Keep parameter names and order identical to the declaration.

### Choosing parameter directions

| Command | Meaning for the caller |
| --- | --- |
| `@param[in]` | Supplies a value the function reads. |
| `@param[out]` | Supplies storage for a result. The previous value is irrelevant. |
| `@param[in,out]` | Supplies initial state that the function updates or may preserve. |

Choose the direction from the behavior. A non-const reference can represent either kind of output. In `json_io::set_attribute()` the initial value matters because a missing key preserves the caller's default.

```text
/**
 * @brief Updates a setting when the input contains its key.
 * @tparam T Destination type convertible from a JSON value.
 * @param[in] input Parsed settings object.
 * @param[in] key Top-level attribute name.
 * @param[in,out] value Caller-supplied default, overwritten only when the key is present.
 * @note A present null value still triggers conversion. Conversion errors propagate.
 */
template <typename T>
void set_attribute(const nlohmann::json& input, const std::string& key, T& value);
```

This example shows the signature only. In the header, place the block directly above the existing template definition.

### Documenting a physical criterion

The distinction between direct contact and a path of contacts matters for aggregate acceptance. This example from `utilities/connectivity.hpp` also records what happens exactly at the cutoff.

```text
/**
 * @brief Checks whether every particle belongs to one connected component.
 * @details Particles are adjacent when @f$d_{ij} < 1.01(R_i + R_j)@f$.
 * Here @f$d_{ij}@f$ is the Cartesian center separation and @f$R_i@f$
 * and @f$R_j@f$ are the particle radii. Equality fails the test.
 * A chain of contacts suffices.
 * @param[in] positions Borrowed particle centers [cm].
 * @param[in] radii Borrowed particle radii [cm], in the same order.
 * @param[in] count Number of particles in each array.
 * @pre Both arrays contain at least @p count entries and @p count is positive.
 * @retval true All particles are reachable from particle zero, including a singleton.
 * @retval false At least one particle is unreachable.
 * @warning A nonpositive count terminates execution through MPIsafe_exit().
 */
bool is_connected(const vec3* positions, const double* radii, int count);
```

### Choosing additional commands

- Use `@details` for assumptions and behavior that need more than one sentence. Refer to parameters in prose with `@p name`.
- Use `@return` for a computed quantity, including its units. Use `@retval` for individual outcomes. Omit both for `void` functions.
- Use `@pre` for caller obligations and `@post` for guarantees after a successful call. State array lengths, valid ranges, lifetimes and aliasing constraints where relevant.
- Use `@throws` for a specific exception and its trigger. Use `@warning` for hazards such as process termination or data loss. Reserve `@note` for useful context.
- Use `@see` to point to a related function or guide. For a scientific model, cite the source and equation number when available and identify any DECCO-specific approximation.

## Scientific and parallel code

- **Units and frames.** Put units in square brackets next to the quantity, such as `[cm]`, `[g]`, `[cm/s]` or `[rad/s]`. Identify dimensionless ratios. Specify the origin, reference frame and sign convention when they affect interpretation.
- **Equations.** Use `@f$ ... @f$` inline and `@f[ ... @f]` for displayed LaTeX. Define symbols and state boundary behavior. Explain the reason for a tolerance when known.
- **Time and state.** Distinguish an integration step from a saved output index. Identify half-step quantities, accumulated values and any state a restart must restore.
- **Parallelism and randomness.** For MPI collectives, state which ranks participate and which rank supplies or receives data. Document OpenMP synchronization requirements, shared state and any dependence on random draw order. Describe only guarantees the implementation provides.

## Before committing

1. Compare the comments with the implementation, including early returns, failure paths and optional build modes.
2. From the repository root, run `doxygen Doxyfile`. Check for new warnings and inspect the affected pages in `docs_build/doxygen/html/index.html`. Check equations, links and parameter tables.
3. If Doxygen lists a function twice, compare the type spellings in its declaration and definition. For example, `double3` and `linalg::aliases::double3` can appear as separate overloads. Prefer consistent spelling. If a duplicate remains, explain why and wrap only the redundant definition in `/// @cond` and `/// @endcond`. Verify that the public entry remains visible.
4. Keep documentation-only commits separate from behavior changes. Leave generated Doxygen output out of Git.
