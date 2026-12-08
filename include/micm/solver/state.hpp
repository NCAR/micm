// Copyright (C) 2023-2026 University Corporation for Atmospheric Research
// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <micm/solver/lu_decomposition.hpp>
#include <micm/solver/temporary_variables.hpp>
#include <micm/system/conditions.hpp>
#include <micm/system/phase.hpp>
#include <micm/system/species.hpp>
#include <micm/util/error.hpp>
#include <micm/util/jacobian.hpp>
#include <micm/util/matrix.hpp>
#include <micm/util/micm_exception.hpp>
#include <micm/util/sparse_matrix.hpp>
#include <micm/util/types.hpp>

#include <algorithm>
#include <cstddef>
#include <initializer_list>
#include <iomanip>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <vector>

namespace micm
{

  /// @brief Invariants that can be used to construct a state
  struct StateParameters
  {
    Index number_of_species_{ 0 };
    Index number_of_constraints_{ 0 };
    Index number_of_rate_constants_{ 0 };
    std::vector<std::string> variable_names_{};
    std::vector<std::string> custom_rate_parameter_labels_{};
    std::set<std::pair<Index, Index>> nonzero_jacobian_elements_{};
    // Default relative tolerance is looser in single precision: 1e-6 is ~8x float epsilon (1.2e-7),
    // which leaves the adaptive solver almost no headroom to drive the error norm below 1.
    Real relative_tolerance_{ static_cast<Real>(std::is_same_v<Real, double> ? 1e-06 : 1e-05) };
    std::vector<Real> absolute_tolerance_{};
    std::vector<Real> mass_matrix_diagonal_{};
  };

  template<
      class DenseMatrixPolicy = StandardDenseMatrix,
      class SparseMatrixPolicy = StandardSparseMatrix,
      class LuDecompositionPolicy = LuDecompositionInPlace<SparseMatrixPolicy>>
  struct State
  {
    template<class U>
    using Vector = typename SparseMatrixPolicy::template VectorType<U>;
    template<class U>
    using VectorView = typename Vector<U>::ConstViewType;
    template<class U>
    using Scalar = typename SparseMatrixPolicy::template ScalarType<U>;

    /// Type of the DenseMatrixPolicy
    using DenseMatrixPolicyType = DenseMatrixPolicy;
    using SparseMatrixPolicyType = SparseMatrixPolicy;
    using LuDecompositionPolicyType = LuDecompositionPolicy;

    struct Views
    {
      VectorView<Real> upper_left_identity_diagonal_;
      VectorView<Index> jacobian_diagonal_elements_;
      VectorView<Real> absolute_tolerance_;

      Views() = default;

      Views(
          const Vector<Real>& upper_left_identity_diagonal,
          const Vector<Index>& jacobian_diagonal_elements,
          const Vector<Real>& absolute_tolerance)
          : upper_left_identity_diagonal_(upper_left_identity_diagonal.GetView()),
            jacobian_diagonal_elements_(jacobian_diagonal_elements.GetView()),
            absolute_tolerance_(absolute_tolerance.GetView())
      {
      }
    };

    /// @brief The number of grid cells stored in the state
    Index number_of_grid_cells_{ 1 };
    /// @brief The concentration of chemicals, varies through time
    DenseMatrixPolicy variables_;
    /// @brief Rate parameters particular to user-defined rate constants, may vary in time
    DenseMatrixPolicy custom_rate_parameters_;
    /// @brief The reaction rates, may vary in time
    DenseMatrixPolicy rate_constants_;
    /// @brief Atmospheric conditions, varies in time
    typename DenseMatrixPolicy::template VectorType<Conditions> conditions_;
    /// @brief The block matrix with an upper left identity, zeros elsewhere
    Vector<Real> upper_left_identity_diagonal_;
    /// @brief The jacobian structure, varies for each solve
    SparseMatrixPolicy jacobian_;
    Vector<Index> jacobian_diagonal_elements_;
    /// @brief Immutable data required for the state
    std::unordered_map<std::string, Index> variable_map_;
    std::unordered_map<std::string, Index> custom_rate_parameter_map_;
    std::vector<std::string> variable_names_{};
    SparseMatrixPolicy lower_matrix_;
    SparseMatrixPolicy upper_matrix_;
    Index state_size_;
    Index constraint_size_;
    std::unique_ptr<TemporaryVariables> temporary_variables_;
    Real relative_tolerance_;
    Vector<Real> absolute_tolerance_;

    Views views_;

    class VariableProxy
    {
      State& state_;
      Index index_;

     public:
      VariableProxy(State& state, Index index)
          : state_(state),
            index_(index)
      {
      }

      operator Real() const;

      VariableProxy& operator=(Real value);

      VariableProxy& operator=(const std::vector<Real>& values);

      VariableProxy& operator=(const VariableProxy& other);

      VariableProxy& operator+=(Real value);

      VariableProxy& operator-=(Real value);

      VariableProxy& operator*=(Real value);

      VariableProxy& operator/=(Real value);

      Real& operator[](Index grid_cell_index);

      const Real& operator[](Index grid_cell_index) const;

      bool operator==(const std::vector<Real>& other) const;

      friend bool operator==(const std::vector<Real>& lhs, const VariableProxy& rhs)
      {
        return rhs == lhs;
      }
    };

    class ConstVariableProxy
    {
      const State& state_;
      Index index_;

     public:
      ConstVariableProxy(const State& state, Index index)
          : state_(state),
            index_(index)
      {
      }

      operator Real() const;

      const Real& operator[](Index grid_cell_index) const;

      bool operator==(const std::vector<Real>& other) const;

      friend bool operator==(const std::vector<Real>& lhs, const ConstVariableProxy& rhs)
      {
        return rhs == lhs;
      }
    };

   public:
    /// @brief Default constructor
    /// Only defined to be used to create default values in types, but a default constructed state is not useable
    State();

    /// @brief Constructor with parameters
    /// @param parameters State dimension information
    State(const StateParameters& parameters, const Index number_of_grid_cells);

    /// @brief Copy constructor
    /// @param other The state object to be copied
    State(const State& other)
    {
      variables_ = other.variables_;
      custom_rate_parameters_ = other.custom_rate_parameters_;
      rate_constants_ = other.rate_constants_;
      conditions_ = other.conditions_;
      upper_left_identity_diagonal_ = other.upper_left_identity_diagonal_;
      jacobian_ = other.jacobian_;
      jacobian_diagonal_elements_ = other.jacobian_diagonal_elements_;
      variable_map_ = other.variable_map_;
      custom_rate_parameter_map_ = other.custom_rate_parameter_map_;
      variable_names_ = other.variable_names_;
      lower_matrix_ = other.lower_matrix_;
      upper_matrix_ = other.upper_matrix_;
      state_size_ = other.state_size_;
      constraint_size_ = other.constraint_size_;
      number_of_grid_cells_ = other.number_of_grid_cells_;
      temporary_variables_ = other.temporary_variables_ ? other.temporary_variables_->Clone() : nullptr;
      relative_tolerance_ = other.relative_tolerance_;
      absolute_tolerance_ = other.absolute_tolerance_;
      views_ = Views(upper_left_identity_diagonal_, jacobian_diagonal_elements_, absolute_tolerance_);
    }

    /// @brief Assignment operator
    /// @param other The state object to be assigned
    /// @return Reference to the assigned state object
    State& operator=(const State& other)
    {
      if (this != &other)
      {
        variables_ = other.variables_;
        custom_rate_parameters_ = other.custom_rate_parameters_;
        rate_constants_ = other.rate_constants_;
        conditions_ = other.conditions_;
        upper_left_identity_diagonal_ = other.upper_left_identity_diagonal_;
        jacobian_ = other.jacobian_;
        jacobian_diagonal_elements_ = other.jacobian_diagonal_elements_;
        variable_map_ = other.variable_map_;
        custom_rate_parameter_map_ = other.custom_rate_parameter_map_;
        variable_names_ = other.variable_names_;
        lower_matrix_ = other.lower_matrix_;
        upper_matrix_ = other.upper_matrix_;
        state_size_ = other.state_size_;
        constraint_size_ = other.constraint_size_;
        number_of_grid_cells_ = other.number_of_grid_cells_;
        temporary_variables_ = other.temporary_variables_ ? other.temporary_variables_->Clone() : nullptr;
        relative_tolerance_ = other.relative_tolerance_;
        absolute_tolerance_ = other.absolute_tolerance_;
        views_ = Views(upper_left_identity_diagonal_, jacobian_diagonal_elements_, absolute_tolerance_);
      }
      return *this;
    }

    /// @brief Move constructor
    /// @param other The state object to be moved
    State(State&& other) noexcept
        : variables_(std::move(other.variables_)),
          custom_rate_parameters_(std::move(other.custom_rate_parameters_)),
          rate_constants_(std::move(other.rate_constants_)),
          conditions_(std::move(other.conditions_)),
          upper_left_identity_diagonal_(std::move(other.upper_left_identity_diagonal_)),
          jacobian_(std::move(other.jacobian_)),
          jacobian_diagonal_elements_(std::move(other.jacobian_diagonal_elements_)),
          variable_map_(std::move(other.variable_map_)),
          custom_rate_parameter_map_(std::move(other.custom_rate_parameter_map_)),
          variable_names_(std::move(other.variable_names_)),
          lower_matrix_(std::move(other.lower_matrix_)),
          upper_matrix_(std::move(other.upper_matrix_)),
          state_size_(other.state_size_),
          constraint_size_(other.constraint_size_),
          number_of_grid_cells_(other.number_of_grid_cells_),
          temporary_variables_(std::move(other.temporary_variables_)),
          relative_tolerance_(other.relative_tolerance_),
          absolute_tolerance_(std::move(other.absolute_tolerance_)),
          views_(upper_left_identity_diagonal_, jacobian_diagonal_elements_, absolute_tolerance_)
    {
    }

    /// @brief Move assignment operator
    /// @param other The state object to be moved
    /// @return Reference to the moved state object
    State& operator=(State&& other) noexcept
    {
      if (this != &other)
      {
        variables_ = std::move(other.variables_);
        custom_rate_parameters_ = std::move(other.custom_rate_parameters_);
        rate_constants_ = std::move(other.rate_constants_);
        conditions_ = std::move(other.conditions_);
        upper_left_identity_diagonal_ = std::move(other.upper_left_identity_diagonal_);
        jacobian_ = std::move(other.jacobian_);
        jacobian_diagonal_elements_ = std::move(other.jacobian_diagonal_elements_);
        variable_map_ = std::move(other.variable_map_);
        custom_rate_parameter_map_ = std::move(other.custom_rate_parameter_map_);
        variable_names_ = std::move(other.variable_names_);
        lower_matrix_ = std::move(other.lower_matrix_);
        upper_matrix_ = std::move(other.upper_matrix_);
        state_size_ = other.state_size_;
        constraint_size_ = other.constraint_size_;
        number_of_grid_cells_ = other.number_of_grid_cells_;
        temporary_variables_ = std::move(other.temporary_variables_);
        relative_tolerance_ = other.relative_tolerance_;
        absolute_tolerance_ = std::move(other.absolute_tolerance_);
        views_ = Views(upper_left_identity_diagonal_, jacobian_diagonal_elements_, absolute_tolerance_);

        other.state_size_ = 0;
        other.constraint_size_ = 0;
        other.number_of_grid_cells_ = 0;
      }
      return *this;
    }

    virtual ~State() = default;

    /// @brief Get the number of grid cells
    /// @return The number of grid cells
    Index NumberOfGridCells() const
    {
      return number_of_grid_cells_;
    }

    /// @brief Square-bracket access operator for state variable index
    /// @param index The index of the variable to access
    /// @return Reference to the variable matrix column corresponding to the given index
    VariableProxy operator[](Index index);

    /// @brief Square-bracket access operator for state variable index (const version)
    /// @param index The index of the variable to access
    /// @return Const reference to the variable matrix column corresponding to the given index
    ConstVariableProxy operator[](Index index) const;

    /// @brief Square-bracket access operator for unique variable name
    /// @param name The unique name of the variable to access
    /// @return VariableProxy proxy object providing access to the values of the named variable
    ///         (e.g., its concentration) across grid cells. This is a proxy, not a direct
    ///         reference to an internal matrix column; see VariableProxy documentation for
    ///         details on single- vs multi-cell access patterns.
    VariableProxy operator[](const std::string& name);

    /// @brief Square-bracket access operator for unique variable name (const version)
    /// @param name The unique name of the variable to access
    /// @return ConstVariableProxy proxy object providing read-only access to the values of the
    ///         named variable across grid cells. This is a proxy, not a direct reference to an
    ///         internal matrix column; see ConstVariableProxy documentation for details on
    ///         single- vs multi-cell access patterns.
    ConstVariableProxy operator[](const std::string& name) const;

    /// @brief Square-bracket access operator for species object
    /// @param species The species object corresponding to the variable to access
    /// @return VariableProxy proxy object providing access to the values of the given species
    ///         across grid cells. This is a proxy, not a direct reference to an internal matrix
    ///         column; see VariableProxy documentation for details on single- vs multi-cell
    ///         access patterns.
    VariableProxy operator[](const Species& species);

    /// @brief Square-bracket access operator for species object (const version)
    /// @param species The species object corresponding to the variable to access
    /// @return ConstVariableProxy proxy object providing read-only access to the values of the
    ///         given species across grid cells. This is a proxy, not a direct reference to an
    ///         internal matrix column; see ConstVariableProxy documentation for details on
    ///         single- vs multi-cell access patterns.
    ConstVariableProxy operator[](const Species& species) const;

    /// @brief Set species' concentrations
    /// @param species_to_concentration
    void SetConcentrations(const std::unordered_map<std::string, std::vector<Real>>& species_to_concentration);

    /// @brief Set a single species concentration
    /// @deprecated This method is deprecated in favor of using the operator[] with species or name to set concentrations,
    /// e.g., state[species] = concentration or state["species_name"] = concentration
    /// @param species the species to set the concentration for
    /// @param concentration concentration [mol m-3]
    void SetConcentration(const Species& species, Real concentration);

    /// @brief Set concentrations for a single species across multiple grid cells
    /// @deprecated This method is deprecated in favor of using the operator[] with species or name to set concentrations,
    /// e.g., state[species] = concentrations or state["species_name"] = concentrations
    /// @param species the species to set the concentrations for
    /// @param concentration vector of concentrations [mol m-3], one per grid cell
    void SetConcentration(const Species& species, const std::vector<Real>& concentration);

    /// @brief Set the concentration for a named element (species or other variable)
    /// @deprecated This method is deprecated in favor of using the operator[] with species or name to set concentrations,
    /// e.g., state[species] = concentration or state["species_name"] = concentration
    /// @param species the name of the element (can be a non-species variable, e.g., number_concentration)
    /// @param concentration concentration value [mol m-3]
    void SetConcentration(const std::string& element, Real concentration);

    /// @brief Set concentrations for a named element (species or other variable) across multiple grid cells
    /// @deprecated This method is deprecated in favor of using the operator[] with species or name to set concentrations,
    /// e.g., state[species] = concentrations or state["species_name"] = concentrations
    /// @param species the name of the element (can be a non-species variable, e.g., number_concentration)
    /// @param concentration vector of concentrations [mol m-3], one per grid cell
    void SetConcentration(const std::string& element, const std::vector<Real>& concentration);

    /// @brief Set custom parameters assuming the values are properly ordered
    /// @param parameters map of custom rate parameters
    void UnsafelySetCustomRateParameters(const std::vector<std::vector<Real>>& parameters);

    /// @brief Set custom parameters for rate constant calculations by label
    /// @param parameters map of custom rate parameters
    void SetCustomRateParameters(const std::unordered_map<std::string, std::vector<Real>>& parameters);

    /// @brief Set a single custom rate constant parameter
    /// @param label parameter label
    /// @param value new parameter value
    void SetCustomRateParameter(const std::string& label, Real value);
    void SetCustomRateParameter(const std::string& label, const std::vector<Real>& values);

    /// @brief Set the relative tolerances
    /// @param relativeTolerance relative tolerance
    void SetRelativeTolerance(Real relative_tolerance);

    /// @brief Set the absolute tolerances per species
    /// @param absoluteTolerance absolute tolerance
    virtual void SetAbsoluteTolerances(const std::vector<Real>& absolute_tolerances);
    virtual void SetAbsoluteTolerances(const Vector<Real>& absolute_tolerances);
    void SetAbsoluteTolerances(std::initializer_list<Real> absolute_tolerances)
    {
      SetAbsoluteTolerances(std::vector<Real>(absolute_tolerances));
    }

    /// @brief Print a header of species to display concentrations with respect to time
    void PrintHeader();

    /// @brief Print state (concentrations) at the given time
    /// @param time solving time
    void PrintState(Real time);
  };

}  // namespace micm

#include "state.inl"
