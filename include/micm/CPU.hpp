// Copyright (C) 2024-2026 University Corporation for Atmospheric Research
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include <micm/Process.hpp>
#include <micm/Solver.hpp>
#include <micm/System.hpp>
#include <micm/Util.hpp>
#include <micm/external_model.hpp>
#include <micm/util/types.hpp>
#include <micm/version.hpp>

namespace micm
{
  using DenseMatrixVector = VectorMatrix<Real, MICM_DEFAULT_VECTOR_SIZE>;
  using SparseMatrixVector = SparseMatrix<Real, SparseMatrixVectorOrdering<MICM_DEFAULT_VECTOR_SIZE>>;

  using DenseMatrixStandard = Matrix<Real>;
  using SparseMatrixStandard = SparseMatrix<Real, SparseMatrixStandardOrdering>;

  using VectorState = State<DenseMatrixVector, SparseMatrixVector>;
  using StandardState = State<DenseMatrixStandard, SparseMatrixStandard>;

  using RosenbrockVectorType = typename RosenbrockSolverParameters::template SolverType<
      ProcessSet<DenseMatrixVector, SparseMatrixVector>,
      LinearSolver<DenseMatrixVector, SparseMatrixVector, LuDecomposition<SparseMatrixVector>>,
      ConstraintSet<DenseMatrixVector, SparseMatrixVector>>;
  using Rosenbrock = Solver<RosenbrockVectorType, State<DenseMatrixVector, SparseMatrixVector>>;

  using RosenbrockStandardType = typename RosenbrockSolverParameters::template SolverType<
      ProcessSet<DenseMatrixStandard, SparseMatrixStandard>,
      LinearSolver<DenseMatrixStandard, SparseMatrixStandard, LuDecomposition<SparseMatrixStandard>>,
      ConstraintSet<DenseMatrixStandard, SparseMatrixStandard>>;
  using RosenbrockStandard = Solver<RosenbrockStandardType, State<DenseMatrixStandard, SparseMatrixStandard>>;

  using BackwardEulerVectorType = typename BackwardEulerSolverParameters::template SolverType<
      ProcessSet<DenseMatrixVector, SparseMatrixVector>,
      LinearSolver<DenseMatrixVector, SparseMatrixVector, LuDecomposition<SparseMatrixVector>>,
      ConstraintSet<DenseMatrixVector, SparseMatrixVector>>;
  using BackwardEuler = Solver<BackwardEulerVectorType, State<DenseMatrixVector, SparseMatrixVector>>;

  using BackwardEulerStandardType = typename BackwardEulerSolverParameters::template SolverType<
      ProcessSet<DenseMatrixStandard, SparseMatrixStandard>,
      LinearSolver<DenseMatrixStandard, SparseMatrixStandard, LuDecomposition<SparseMatrixStandard>>,
      ConstraintSet<DenseMatrixStandard, SparseMatrixStandard>>;
  using BackwardEulerStandard = Solver<BackwardEulerStandardType, State<DenseMatrixStandard, SparseMatrixStandard>>;

  using RosenbrockThreeStageBuilder = CpuSolverBuilder<RosenbrockSolverParameters, DenseMatrixVector, SparseMatrixVector>;
  using BackwardEulerBuilder = CpuSolverBuilder<
      BackwardEulerSolverParameters,
      DenseMatrixVector,
      SparseMatrixVector,
      LuDecompositionDoolittleInPlace<SparseMatrixVector>>;
}  // namespace micm