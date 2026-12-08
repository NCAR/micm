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

  // The CPU types use the in-place Mozart LU decomposition, which is the default for CpuSolverBuilder
  // and State. At vector length 4 it factors the Jacobian about 2 times faster than the separate
  // Doolittle LU decomposition.
  using VectorState = State<DenseMatrixVector, SparseMatrixVector>;
  using StandardState = State<DenseMatrixStandard, SparseMatrixStandard>;

  using RosenbrockVectorType = typename RosenbrockSolverParameters::template SolverType<
      ProcessSet<DenseMatrixVector, SparseMatrixVector>,
      LinearSolverInPlace<DenseMatrixVector, SparseMatrixVector>,
      ConstraintSet<DenseMatrixVector, SparseMatrixVector>>;
  using Rosenbrock = Solver<RosenbrockVectorType, VectorState>;

  using RosenbrockStandardType = typename RosenbrockSolverParameters::template SolverType<
      ProcessSet<DenseMatrixStandard, SparseMatrixStandard>,
      LinearSolverInPlace<DenseMatrixStandard, SparseMatrixStandard>,
      ConstraintSet<DenseMatrixStandard, SparseMatrixStandard>>;
  using RosenbrockStandard = Solver<RosenbrockStandardType, StandardState>;

  using BackwardEulerVectorType = typename BackwardEulerSolverParameters::template SolverType<
      ProcessSet<DenseMatrixVector, SparseMatrixVector>,
      LinearSolverInPlace<DenseMatrixVector, SparseMatrixVector>,
      ConstraintSet<DenseMatrixVector, SparseMatrixVector>>;
  using BackwardEuler = Solver<BackwardEulerVectorType, VectorState>;

  using BackwardEulerStandardType = typename BackwardEulerSolverParameters::template SolverType<
      ProcessSet<DenseMatrixStandard, SparseMatrixStandard>,
      LinearSolverInPlace<DenseMatrixStandard, SparseMatrixStandard>,
      ConstraintSet<DenseMatrixStandard, SparseMatrixStandard>>;
  using BackwardEulerStandard = Solver<BackwardEulerStandardType, StandardState>;

  using RosenbrockThreeStageBuilder = CpuSolverBuilder<RosenbrockSolverParameters, DenseMatrixVector, SparseMatrixVector>;
  using BackwardEulerBuilder = CpuSolverBuilder<BackwardEulerSolverParameters, DenseMatrixVector, SparseMatrixVector>;
}  // namespace micm