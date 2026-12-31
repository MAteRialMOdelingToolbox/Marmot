/* ---------------------------------------------------------------------
 *                                       _
 *  _ __ ___   __ _ _ __ _ __ ___   ___ | |_
 * | '_ ` _ \ / _` | '__| '_ ` _ \ / _ \| __|
 * | | | | | | (_| | |  | | | | | | (_) | |_
 * |_| |_| |_|\__,_|_|  |_| |_| |_|\___/ \__|
 *
 * Unit of Strength of Materials and Structural Analysis
 * University of Innsbruck,
 * 2020 - today
 *
 * festigkeitslehre@uibk.ac.at
 *
 * This file is part of the MAteRialMOdellingToolbox (marmot).
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 * The full text of the license can be found in the file LICENSE.md at
 * the top level directory of marmot.
 * ---------------------------------------------------------------------
 */
#pragma once
#include "Eigen/Core"
/* Fastor/Fastor.h ends with `#pragma warning( default : ... )`; scope it so it neither overrides the build's warning
 * flags nor leaks into consumers. */
#ifdef _MSC_VER
#  pragma warning( push )
#endif
#include "Fastor/Fastor.h"
#ifdef _MSC_VER
#  pragma warning( pop )
#endif
#include "Marmot/MarmotAutomaticDifferentiationTypes.h"
#include "Marmot/MarmotConstants.h"
#include "Marmot/MarmotTensor.h"

namespace Marmot::Math::Tensors {

  /**
   * @brief Compile-time trait to detect whether a pack of tensor dimensions describes a square rank-2 tensor
   * @tparam Rest the pack of tensor dimensions
   *
   * Used to gate symmetry-exploiting code paths in numerical/automatic differentiation routines, which are only
   * meaningful for a rank-2 tensor argument with equal dimensions (e.g. the right Cauchy-Green tensor).
   */
  template < size_t... Rest >
  struct IsSquareRank2Tensor {
    /// @c true if the pack describes a square rank-2 tensor (never, for the general case).
    static constexpr bool value = false;
    // a harmless placeholder: never meaningful since value is false, but its mere presence keeps
    // `IsSquareRank2Tensor<Rest...>::dim` well-formed for non-rank-2 packs. `if constexpr` only discards the
    // *branch* taken for an unmet condition, not name lookup within the condition expression itself, so
    // `IsSquareRank2Tensor<Rest...>::dim` appearing alongside `::value` in an `&&` chain must resolve for every
    // instantiation, not just the rank-2 one, even though it is never reached at runtime.
    /// Dimension of the square rank-2 tensor (0 for the general case).
    static constexpr size_t dim = 0;
  };

  /// \cond DOXYGEN_SKIP
  // Specialisation for two dimensions is hidden from Doxygen: both the primary template and this specialisation
  // would get the same documentation IDs (duplicate targets in the Sphinx build).
  template < size_t dim1, size_t dim2 >
  struct IsSquareRank2Tensor< dim1, dim2 > {
    static constexpr bool   value = ( dim1 == dim2 );
    static constexpr size_t dim   = dim1;
  };
  /// \endcond

  namespace FastorTensors {

    using Tensor3d      = Fastor::Tensor< double, 3 >;
    using Tensor33d     = Fastor::Tensor< double, 3, 3 >;
    using Tensor333d    = Fastor::Tensor< double, 3, 3, 3 >;
    using Tensor3333d   = Fastor::Tensor< double, 3, 3, 3, 3 >;
    using Tensor333333d = Fastor::Tensor< double, 3, 3, 3, 3, 3, 3 >;
    using Tensor6d      = Fastor::Tensor< double, 6 >;
    using Tensor9d      = Fastor::Tensor< double, 9 >;
    using Tensor18d     = Fastor::Tensor< double, 18 >;

    using TensorMap33d = Fastor::TensorMap< double, 3, 3 >;

    template < typename T >
    using Tensor3t = Fastor::Tensor< T, 3 >;
    template < typename T >
    using Tensor33t = Fastor::Tensor< T, 3, 3 >;
    template < typename T >
    using Tensor333t = Fastor::Tensor< T, 3, 3, 3 >;
    template < typename T >
    using Tensor3333t = Fastor::Tensor< T, 3, 3, 3, 3 >;
    template < typename T >
    using Tensor6t = Fastor::Tensor< T, 6 >;
    template < typename T >
    using Tensor9t = Fastor::Tensor< T, 9 >;
    template < typename T >
    using Tensor18t = Fastor::Tensor< T, 18 >;

    using TensorMap3d    = Fastor::TensorMap< double, 3 >;
    using TensorMap33d   = Fastor::TensorMap< double, 3, 3 >;
    using TensorMap333d  = Fastor::TensorMap< double, 3, 3, 3 >;
    using TensorMap3333d = Fastor::TensorMap< double, 3, 3, 3, 3 >;
    using TensorMap6d    = Fastor::TensorMap< double, 6 >;
    using TensorMap9d    = Fastor::TensorMap< double, 9 >;
    using TensorMap18d   = Fastor::TensorMap< double, 18 >;

    using Tensor93d = Fastor::Tensor< double, 9, 3 >;
    using Tensor39d = Fastor::Tensor< double, 3, 9 >;
    using Tensor99d = Fastor::Tensor< double, 9, 9 >;

    template < typename T >
    using Tensor93t = Fastor::Tensor< T, 9, 3 >;
    template < typename T >
    using Tensor39t = Fastor::Tensor< T, 3, 9 >;
    template < typename T >
    using Tensor99t = Fastor::Tensor< T, 9, 9 >;

    using TensorMap93d = Fastor::TensorMap< double, 9, 3 >;
    using TensorMap39d = Fastor::TensorMap< double, 3, 9 >;
    using TensorMap99d = Fastor::TensorMap< double, 9, 9 >;

    namespace Spatial3D {
      inline const Tensor33d I = Tensor33d( ( Eigen::Matrix3d() << Eigen::Matrix3d::Identity() ).finished().data(),
                                            Fastor::ColumnMajor );

      inline const Tensor333d LeviCivita = Tensor333d( Tensors::Initialize_LeviCivita3D().data(), Fastor::ColumnMajor );

      inline const Tensor3333d IHyd = Tensor3333d( Tensors::Initialize_I2xI2().data(), Fastor::ColumnMajor );

      inline const Tensor3333d ISymm = Tensor3333d( Tensors::Initialize_Isym().data(), Fastor::ColumnMajor );

      inline const Tensor3333d ISkew = Tensor3333d( Tensors::Initialize_Iskew().data(), Fastor::ColumnMajor );

      inline const Tensor3333d I4 = Tensor3333d( Tensors::Initialize_IFourthOrder().data(), Fastor::ColumnMajor );

      inline const Tensor3333d ITranspose = Tensor3333d( Tensors::Initialize_IFourthOrderTranspose().data(),
                                                         Fastor::ColumnMajor );

      inline const Tensor3333d Deviatoric = I4 - 1. / 3 * IHyd;

      inline const Tensor3333d DeviatoricTranspose = Fastor::transpose( Deviatoric );

      inline const Tensor3333d DeviatoricSymmetric = ISymm - 1. / 3 * IHyd;

    } // namespace Spatial3D

  }   // namespace FastorTensors

  /**
   * @brief The index names for Fastor::einsum; the names with `to_` set the order of the result.
   *
   * @note Contract two tensors per call. With three or more, Fastor chooses from the sizes which pair it contracts
   * first, and the result can come out in another index order than its type says. With unequal sizes, an output index
   * does not correct this either.
   */
  namespace FastorIndices {
    enum IndexTag { i_, j_, k_, l_, m_, n_, o_, p_, A_, B_, I_, J_, K_, L_, M_, N_, P_ };

    using A      = Fastor::Index< A_ >;
    using Ai     = Fastor::Index< A_, i_ >;
    using AiBj   = Fastor::Index< A_, i_, B_, j_ >;
    using AimB   = Fastor::Index< A_, i_, m_, B_ >;
    using Aimn   = Fastor::Index< A_, i_, m_, n_ >;
    using AB     = Fastor::Index< A_, B_ >;
    using ABj    = Fastor::Index< A_, B_, j_ >;
    using Am     = Fastor::Index< A_, m_ >;
    using B      = Fastor::Index< B_ >;
    using Bij    = Fastor::Index< B_, i_, j_ >;
    using IJ     = Fastor::Index< I_, J_ >;
    using IJKL   = Fastor::Index< I_, J_, K_, L_ >;
    using IJML   = Fastor::Index< I_, J_, M_, L_ >;
    using IK     = Fastor::Index< I_, K_ >;
    using Ii     = Fastor::Index< I_, i_ >;
    using IikK   = Fastor::Index< I_, i_, k_, K_ >;
    using Ik     = Fastor::Index< I_, k_ >;
    using IL     = Fastor::Index< I_, L_ >;
    using IM     = Fastor::Index< I_, M_ >;
    using IP     = Fastor::Index< I_, P_ >;
    using Im     = Fastor::Index< I_, m_ >;
    using JI     = Fastor::Index< J_, I_ >;
    using JK     = Fastor::Index< J_, K_ >;
    using JL     = Fastor::Index< J_, L_ >;
    using Jk     = Fastor::Index< J_, k_ >;
    using KI     = Fastor::Index< K_, I_ >;
    using KIL    = Fastor::Index< K_, I_, L_ >;
    using KJ     = Fastor::Index< K_, J_ >;
    using KJN    = Fastor::Index< K_, J_, N_ >;
    using KL     = Fastor::Index< K_, L_ >;
    using KLMN   = Fastor::Index< K_, L_, M_, N_ >;
    using KLMP   = Fastor::Index< K_, L_, M_, P_ >;
    using KLNM   = Fastor::Index< K_, L_, N_, M_ >;
    using KLPM   = Fastor::Index< K_, L_, P_, M_ >;
    using KLm    = Fastor::Index< K_, L_, m_ >;
    using KMJ    = Fastor::Index< K_, M_, J_ >;
    using KMN    = Fastor::Index< K_, M_, N_ >;
    using Ki     = Fastor::Index< K_, i_ >;
    using Kk     = Fastor::Index< K_, k_ >;
    using L      = Fastor::Index< L_ >;
    using LI     = Fastor::Index< L_, I_ >;
    using LK     = Fastor::Index< L_, K_ >;
    using LN     = Fastor::Index< L_, N_ >;
    using Lm     = Fastor::Index< L_, m_ >;
    using LmN    = Fastor::Index< L_, m_, N_ >;
    using Li     = Fastor::Index< L_, i_ >;
    using LM     = Fastor::Index< L_, M_ >;
    using MJKL   = Fastor::Index< M_, J_, K_, L_ >;
    using MK     = Fastor::Index< M_, K_ >;
    using ML     = Fastor::Index< M_, L_ >;
    using Ml     = Fastor::Index< M_, l_ >;
    using MNL    = Fastor::Index< M_, N_, L_ >;
    using MPm    = Fastor::Index< M_, P_, m_ >;
    using Mi     = Fastor::Index< M_, i_ >;
    using NLJl   = Fastor::Index< N_, L_, J_, l_ >;
    using Nm     = Fastor::Index< N_, m_ >;
    using PL     = Fastor::Index< P_, L_ >;
    using Pm     = Fastor::Index< P_, m_ >;
    using i      = Fastor::Index< i_ >;
    using iA     = Fastor::Index< i_, A_ >;
    using iABj   = Fastor::Index< i_, A_, B_, j_ >;
    using iAkB   = Fastor::Index< i_, A_, k_, B_ >;
    using iB     = Fastor::Index< i_, B_ >;
    using iI     = Fastor::Index< i_, I_ >;
    using iIKL   = Fastor::Index< i_, I_, K_, L_ >;
    using iIjJ   = Fastor::Index< i_, I_, j_, J_ >;
    using iIkK   = Fastor::Index< i_, I_, k_, K_ >;
    using iIkL   = Fastor::Index< i_, I_, k_, L_ >;
    using iImn   = Fastor::Index< i_, I_, m_, n_ >;
    using iJ     = Fastor::Index< i_, J_ >;
    using iJKL   = Fastor::Index< i_, J_, K_, L_ >;
    using iJLl   = Fastor::Index< i_, J_, L_, l_ >;
    using iJkL   = Fastor::Index< i_, J_, k_, L_ >;
    using iJl    = Fastor::Index< i_, J_, l_ >;
    using iK     = Fastor::Index< i_, K_ >;
    using iKjL   = Fastor::Index< i_, K_, j_, L_ >;
    using iL     = Fastor::Index< i_, L_ >;
    using iM     = Fastor::Index< i_, M_ >;
    using iN     = Fastor::Index< i_, N_ >;
    using iNL    = Fastor::Index< i_, N_, L_ >;
    using ij     = Fastor::Index< i_, j_ >;
    using ijA    = Fastor::Index< i_, j_, A_ >;
    using ijB    = Fastor::Index< i_, j_, B_ >;
    using ijKJ   = Fastor::Index< i_, j_, K_, J_ >;
    using ijKL   = Fastor::Index< i_, j_, K_, L_ >;
    using ijK    = Fastor::Index< i_, j_, K_ >;
    using ijL    = Fastor::Index< i_, j_, L_ >;
    using ijM    = Fastor::Index< i_, j_, M_ >;
    using ilK    = Fastor::Index< i_, l_, K_ >;
    using ijLm   = Fastor::Index< i_, j_, L_, m_ >;
    using ijk    = Fastor::Index< i_, j_, k_ >;
    using ijkB   = Fastor::Index< i_, j_, k_, B_ >;
    using ijkK   = Fastor::Index< i_, j_, k_, K_ >;
    using ijkl   = Fastor::Index< i_, j_, k_, l_ >;
    using klmnop = Fastor::Index< k_, l_, m_, n_, o_, p_ >;
    using ijl    = Fastor::Index< i_, j_, l_ >;
    using ijm    = Fastor::Index< i_, j_, m_ >;
    using ijml   = Fastor::Index< i_, j_, m_, l_ >;
    using ijmn   = Fastor::Index< i_, j_, m_, n_ >;
    using ijnk   = Fastor::Index< i_, j_, n_, k_ >;
    using ijnm   = Fastor::Index< i_, j_, n_, m_ >;
    using ik     = Fastor::Index< i_, k_ >;
    using il     = Fastor::Index< i_, l_ >;
    using im     = Fastor::Index< i_, m_ >;
    using imk    = Fastor::Index< i_, m_, k_ >;
    using imkl   = Fastor::Index< i_, m_, k_, l_ >;
    using imL    = Fastor::Index< i_, m_, L_ >;
    using imLk   = Fastor::Index< i_, m_, L_, k_ >;
    using in     = Fastor::Index< i_, n_ >;
    using inB    = Fastor::Index< i_, n_, B_ >;
    using inkB   = Fastor::Index< i_, n_, k_, B_ >;
    using j      = Fastor::Index< j_ >;
    using jA     = Fastor::Index< j_, A_ >;
    using jB     = Fastor::Index< j_, B_ >;
    using jI     = Fastor::Index< j_, I_ >;
    using jJ     = Fastor::Index< j_, J_ >;
    using jL     = Fastor::Index< j_, L_ >;
    using jM     = Fastor::Index< j_, M_ >;
    using jLm    = Fastor::Index< j_, L_, m_ >;
    using ji     = Fastor::Index< j_, i_ >;
    using jin    = Fastor::Index< j_, i_, n_ >;
    using jk     = Fastor::Index< j_, k_ >;
    using jK     = Fastor::Index< j_, K_ >;
    using jkB    = Fastor::Index< j_, k_, B_ >;
    using jkl    = Fastor::Index< j_, k_, l_ >;
    using jl     = Fastor::Index< j_, l_ >;
    using jn     = Fastor::Index< j_, n_ >;
    using jLM    = Fastor::Index< j_, L_, M_ >;
    using k      = Fastor::Index< k_ >;
    using kA     = Fastor::Index< k_, A_ >;
    using kB     = Fastor::Index< k_, B_ >;
    using kI     = Fastor::Index< k_, I_ >;
    using kK     = Fastor::Index< k_, K_ >;
    using kL     = Fastor::Index< k_, L_ >;
    using kM     = Fastor::Index< k_, M_ >;
    using kNL    = Fastor::Index< k_, N_, L_ >;
    using kj     = Fastor::Index< k_, j_ >;
    using kJ     = Fastor::Index< k_, J_ >;
    using kl     = Fastor::Index< k_, l_ >;
    using klmn   = Fastor::Index< k_, l_, m_, n_ >;
    using km     = Fastor::Index< k_, m_ >;
    using klK    = Fastor::Index< k_, l_, K_ >;
    using l      = Fastor::Index< l_ >;
    using lB     = Fastor::Index< l_, B_ >;
    using lI     = Fastor::Index< l_, I_ >;
    using lL     = Fastor::Index< l_, L_ >;
    using lm     = Fastor::Index< l_, m_ >;
    using li     = Fastor::Index< l_, i_ >;
    using lj     = Fastor::Index< l_, j_ >;
    using ljm    = Fastor::Index< l_, j_, m_ >;
    using m      = Fastor::Index< m_ >;
    using mij    = Fastor::Index< m_, i_, j_ >;
    using mK     = Fastor::Index< m_, K_ >;
    using mL     = Fastor::Index< m_, L_ >;
    using mLl    = Fastor::Index< m_, L_, l_ >;
    using mj     = Fastor::Index< m_, j_ >;
    using mjL    = Fastor::Index< m_, j_, L_ >;
    using mn     = Fastor::Index< m_, n_ >;
    using mnBj   = Fastor::Index< m_, n_, B_, j_ >;
    using mnKL   = Fastor::Index< m_, n_, K_, L_ >;
    using mnij   = Fastor::Index< m_, n_, i_, j_ >;
    using mnkl   = Fastor::Index< m_, n_, k_, l_ >;
    using mnkB   = Fastor::Index< m_, n_, k_, B_ >;
    using mnkL   = Fastor::Index< m_, n_, k_, L_ >;
    using nB     = Fastor::Index< n_, B_ >;
    using nkl    = Fastor::Index< n_, k_, l_ >;
    using mo     = Fastor::Index< m_, o_ >;
    using mMK    = Fastor::Index< m_, M_, K_ >;
    using okl    = Fastor::Index< o_, k_, l_ >;

    using ijklmn = Fastor::Index< i_, j_, k_, l_, m_, n_ >;
    using ijmM   = Fastor::Index< i_, j_, m_, M_ >;

    using to_IJKL   = Fastor::OIndex< I_, J_, K_, L_ >;
    using to_IJkK   = Fastor::OIndex< I_, J_, k_, K_ >;
    using to_IJkL   = Fastor::OIndex< I_, J_, k_, L_ >;
    using to_IikK   = Fastor::OIndex< I_, i_, k_, K_ >;
    using to_IjkK   = Fastor::OIndex< I_, j_, k_, K_ >;
    using to_Ii     = Fastor::OIndex< I_, i_ >;
    using to_NLJl   = Fastor::OIndex< N_, L_, J_, l_ >;
    using to_iIKL   = Fastor::OIndex< i_, I_, K_, L_ >;
    using to_iIjJ   = Fastor::OIndex< i_, I_, j_, J_ >;
    using to_iImn   = Fastor::OIndex< i_, I_, m_, n_ >;
    using to_i      = Fastor::OIndex< i_ >;
    using to_iBj    = Fastor::OIndex< i_, B_, j_ >;
    using to_ij     = Fastor::OIndex< i_, j_ >;
    using to_ijB    = Fastor::OIndex< i_, j_, B_ >;
    using to_ijIJ   = Fastor::OIndex< i_, j_, I_, J_ >;
    using to_ijKL   = Fastor::OIndex< i_, j_, K_, L_ >;
    using to_ijL    = Fastor::OIndex< i_, j_, L_ >;
    using to_ijLk   = Fastor::OIndex< i_, j_, L_, k_ >;
    using to_ijLm   = Fastor::OIndex< i_, j_, L_, m_ >;
    using to_ijk    = Fastor::OIndex< i_, j_, k_ >;
    using to_ikl    = Fastor::OIndex< i_, k_, l_ >;
    using to_ijkK   = Fastor::OIndex< i_, j_, k_, K_ >;
    using to_ijkL   = Fastor::OIndex< i_, j_, k_, L_ >;
    using to_ijKl   = Fastor::OIndex< i_, j_, K_, l_ >;
    using to_ijkl   = Fastor::OIndex< i_, j_, k_, l_ >;
    using to_ijm    = Fastor::OIndex< i_, j_, m_ >;
    using to_ijmM   = Fastor::OIndex< i_, j_, m_, M_ >;
    using to_jAB    = Fastor::OIndex< j_, A_, B_ >;
    using to_jAkB   = Fastor::OIndex< j_, A_, k_, B_ >;
    using to_ji     = Fastor::OIndex< j_, i_ >;
    using to_jk     = Fastor::OIndex< j_, k_ >;
    using to_jl     = Fastor::OIndex< j_, l_ >;
    using to_jikL   = Fastor::OIndex< j_, i_, k_, L_ >;
    using to_jikl   = Fastor::OIndex< j_, i_, k_, l_ >;
    using to_jkiB   = Fastor::OIndex< j_, k_, i_, B_ >;
    using to_jimL   = Fastor::OIndex< j_, i_, m_, L_ >;
    using to_AB     = Fastor::OIndex< A_, B_ >;
    using to_ABj    = Fastor::OIndex< A_, B_, j_ >;
    using to_AiBj   = Fastor::OIndex< A_, i_, B_, j_ >;
    using to_Aij    = Fastor::OIndex< A_, i_, j_ >;
    using to_AimB   = Fastor::OIndex< A_, i_, m_, B_ >;
    using to_AnBj   = Fastor::OIndex< A_, n_, B_, j_ >;
    using to_ik     = Fastor::OIndex< i_, k_ >;
    using to_kK     = Fastor::OIndex< k_, K_ >;
    using to_kL     = Fastor::OIndex< k_, L_ >;
    using to_ijklmn = Fastor::OIndex< i_, j_, k_, l_, m_, n_ >;
    using to_ijK    = Fastor::OIndex< i_, j_, K_ >;
    using to_ijM    = Fastor::OIndex< i_, j_, M_ >;
    using to_ljk    = Fastor::OIndex< l_, j_, k_ >;
    using to_lmjk   = Fastor::OIndex< l_, m_, j_, k_ >;
  } // namespace FastorIndices

  /**
   * @brief Map a Fastor Tensor (const) to an Eigen Map (row-major, const)
   * @tparam T scalar type
   * @tparam nRows number of rows
   * @tparam nCols number of columns
   * @param fastor a Fastor Tensor
   * @return an Eigen Map
   * @note This function works for second rank tensors (matrices) of size nRows x nCols.
   */
  template < typename T,
             size_t nRows,
             size_t nCols,
             typename = std::enable_if< !std::is_const< std::remove_reference< T > >::value > >
  auto inline mapEigenToFastor( const Fastor::Tensor< T, nRows, nCols >& fastor )
  {
    return Eigen::Map< const Eigen::Matrix< T, nRows, nCols, Eigen::RowMajor > >( fastor.data() );
  }

  /**
   * @brief Map a Fastor Tensor to an Eigen Map (row-major)
   * @tparam T scalar type
   * @tparam nRows number of rows
   * @tparam nCols number of columns
   * @param fastor a Fastor Tensor
   * @return an Eigen Map
   * @note This function works for second rank tensors (matrices) of size nRows x nCols.
   */
  template < typename T, size_t nRows, size_t nCols, typename = void >
  auto inline mapEigenToFastor( Fastor::Tensor< T, nRows, nCols >& fastor )
  {
    return Eigen::Map< Eigen::Matrix< T, nRows, nCols, Eigen::RowMajor > >( fastor.data() );
  }

  /**
   * @brief Map a Fastor Tensor to an Eigen Map (column vector)
   * @tparam T scalar type
   * @tparam nRows number of rows
   * @param fastor a Fastor Tensor
   * @return an Eigen Map
   * @note This function works for first rank tensors (vectors) of size nRows.
   */
  template < typename T, size_t nRows, typename = void >
  auto inline mapEigenToFastor( const Fastor::Tensor< T, nRows >& fastor )
  {
    return Eigen::Map< Eigen::Matrix< T, nRows, 1 > >( fastor.data() );
  }

  /**
   * @brief Map a Fastor TensorMap to an Eigen Map (column vector)
   * @tparam T scalar type
   * @tparam nRows number of rows
   * @param fastor a Fastor TensorMap
   * @return an Eigen Map
   * @note This function works only for first rank tensors (vectors) of size nRows.
   */
  template < typename T, size_t nRows, typename = void >
  auto inline mapEigenToFastor( const Fastor::TensorMap< T, nRows >& fastor )
  {
    return Eigen::Map< Eigen::Matrix< T, nRows, 1 > >( fastor.data() );
  }

  /**
   * @brief Map a Fastor TensorMap to an Eigen Map (row-major)
   * @tparam T scalar type
   * @tparam nRows number of rows
   * @tparam nCols number of columns
   * @param fastor a Fastor TensorMap
   * @return an Eigen Map
   *
   * @note This function works only for second rank tensors (matrices) of size nRows x nCols.
   *
   */
  template < typename T, size_t nRows, size_t nCols, typename = void >
  auto inline mapEigenToFastor( const Fastor::TensorMap< T, nRows, nCols >& fastor )
  {
    return Eigen::Map< Eigen::Matrix< T, nRows, nCols, Eigen::RowMajor > >( fastor.data() );
  }

  /**
   * @brief Map a Fastor Tensor (const) to an Eigen Map (row-major, const)
   * @tparam T scalar type
   * @tparam n1 size of the first dimension
   * @tparam n2 size of the second dimension
   * @tparam n3 size of the third dimension
   * @param fastor a Fastor Tensor
   * @return an Eigen Map
   * @note This function works for third rank tensors of size n1 x n2 x n3. The map has n1 rows and n2 * n3 columns,
   * i.e. fastor(i, j, k) = map(i, j * n3 + k).
   */
  template < typename T, size_t n1, size_t n2, size_t n3 >
  auto inline mapEigenToFastor( const Fastor::Tensor< T, n1, n2, n3 >& fastor )
  {
    return Eigen::Map< const Eigen::Matrix< T, n1, n2 * n3, Eigen::RowMajor > >( fastor.data() );
  }

  /**
   * @brief Map a Fastor Tensor to an Eigen Map (row-major)
   * @tparam T scalar type
   * @tparam n1 size of the first dimension
   * @tparam n2 size of the second dimension
   * @tparam n3 size of the third dimension
   * @param fastor a Fastor Tensor
   * @return an Eigen Map
   * @note This function works for third rank tensors of size n1 x n2 x n3. The map has n1 rows and n2 * n3 columns,
   * i.e. fastor(i, j, k) = map(i, j * n3 + k).
   */
  template < typename T, size_t n1, size_t n2, size_t n3 >
  auto inline mapEigenToFastor( Fastor::Tensor< T, n1, n2, n3 >& fastor )
  {
    return Eigen::Map< Eigen::Matrix< T, n1, n2 * n3, Eigen::RowMajor > >( fastor.data() );
  }

  /**
   * @brief Map a Fastor Tensor (const) to an Eigen Map (row-major, const)
   * @tparam T scalar type
   * @tparam n1 size of the first dimension
   * @tparam n2 size of the second dimension
   * @tparam n3 size of the third dimension
   * @tparam n4 size of the fourth dimension
   * @param fastor a Fastor Tensor
   * @return an Eigen Map
   * @note This function works for fourth rank tensors of size n1 x n2 x n3 x n4. The map has n1 * n2 rows and
   * n3 * n4 columns, i.e. fastor(i, j, k, l) = map(i * n2 + j, k * n4 + l).
   */
  template < typename T, size_t n1, size_t n2, size_t n3, size_t n4 >
  auto inline mapEigenToFastor( const Fastor::Tensor< T, n1, n2, n3, n4 >& fastor )
  {
    return Eigen::Map< const Eigen::Matrix< T, n1 * n2, n3 * n4, Eigen::RowMajor > >( fastor.data() );
  }

  /**
   * @brief Map a Fastor Tensor to an Eigen Map (row-major)
   * @tparam T scalar type
   * @tparam n1 size of the first dimension
   * @tparam n2 size of the second dimension
   * @tparam n3 size of the third dimension
   * @tparam n4 size of the fourth dimension
   * @param fastor a Fastor Tensor
   * @return an Eigen Map
   * @note This function works for fourth rank tensors of size n1 x n2 x n3 x n4. The map has n1 * n2 rows and
   * n3 * n4 columns, i.e. fastor(i, j, k, l) = map(i * n2 + j, k * n4 + l).
   */
  template < typename T, size_t n1, size_t n2, size_t n3, size_t n4 >
  auto inline mapEigenToFastor( Fastor::Tensor< T, n1, n2, n3, n4 >& fastor )
  {
    return Eigen::Map< Eigen::Matrix< T, n1 * n2, n3 * n4, Eigen::RowMajor > >( fastor.data() );
  }

  /**
   * @brief Copy an Eigen matrix to a Fastor tensor of the same shape
   * @details Copies through mapEigenToFastor(), not through the constructor Fastor::Tensor( data, ColumnMajor ), whose
   * transposition of the copied data GCC 15 reports as a read of uninitialized memory (-Wmaybe-uninitialized).
   * @param eigen an Eigen matrix
   * @return a Fastor tensor \f$ t_{ij} \f$ with the entries \f$ e_{ij} \f$ of @p eigen
   */
  template < typename T, int nRows, int nCols, int Options, int MaxRows, int MaxCols >
  Fastor::Tensor< T, nRows, nCols > inline copyEigenToFastor(
    const Eigen::Matrix< T, nRows, nCols, Options, MaxRows, MaxCols >& eigen )
  {
    Fastor::Tensor< T, nRows, nCols > fastor;
    mapEigenToFastor( fastor ) = eigen;
    return fastor;
  }

  /**
   * @brief Copy an Eigen vector (a row or a column) to a first-order Fastor tensor
   * @details See copyEigenToFastor() for why this does not use a constructor of Fastor::Tensor.
   * @param eigen an Eigen vector
   * @return a Fastor tensor \f$ t_{i} \f$ with the entries \f$ e_{i} \f$ of @p eigen
   */
  template < typename Derived >
  Fastor::Tensor< typename Derived::Scalar, Derived::SizeAtCompileTime > inline copyEigenVectorToFastor(
    const Eigen::MatrixBase< Derived >& eigen )
  {
    static_assert( Derived::IsVectorAtCompileTime, "copyEigenVectorToFastor() takes a vector of fixed size" );
    Fastor::Tensor< typename Derived::Scalar, Derived::SizeAtCompileTime > fastor;
    for ( Eigen::Index i = 0; i < eigen.size(); ++i )
      fastor( i ) = eigen( i );
    return fastor;
  }

  /**
   * @brief Copy a Fastor tensor to a column-major array
   * @tparam TensorType a Fastor tensor type
   * @tparam T scalar type
   * @tparam Rest a pack of sizes specifying the dimensions of the tensor
   * @param target pointer to the target array
   * @param source a Fastor tensor
   */
  template < template < typename, size_t... > class TensorType, typename T, size_t... Rest >
  void inline copyFastorToColumnMajor( T* target, const TensorType< T, Rest... >& source )
  {
    ( Fastor::TensorMap< T, Rest... >( target ) ) = Fastor::torowmajor( source );
  }

  /**
   * @brief Dimension types for reduceTo2D and expandTo3D
   */
  enum DimensionType {
    U, ///< displacement dimension
    W  ///< rotation dimension
  };

  /**
   * @brief Reduce a 3D Fastor tensor to a 2D Fastor tensor
   * @tparam dims a pack of DimensionType specifying the conversion from 3D to 2D
   * @tparam T scalar type
   * @tparam dims3D a pack of sizes specifying the dimensions of the 3D tensor
   * @param theTensor3D a 3D input tensor
   * @return the reduced 2D tensor
   *
   * This function is used to reduce a displacement and/or rotation tensor in 3D to a
   * displacement and/or rotation tensor in 2D. The conversion is specified by the
   * pack of DimensionType. For displacements (DimensionType U) the dimension is reduced from 3 to 2,
   * for rotations (DimensionType W) the dimension is reduced from 3 to 1.
   */
  template < DimensionType... dims, typename T, size_t... dims3D >
  auto inline reduceTo2D( const Fastor::Tensor< T, dims3D... >& theTensor3D )
  {

    static_assert( sizeof...( dims ) == sizeof...( dims3D ),
                   "CONVERSION PACK (1) AND TENSOR-ORDER PACK (2) MUST HAVE SAME LENGTH" );

    return theTensor3D( Fastor::fseq < dims == U ? 0 : 2, dims == U ? 2 : 3 > ()... );
  }

  /**
   * @brief Overload of reduceTo2d for AbstractTensor inputs
   * @tparam Derived derived scalar type
   * @tparam order order of the tensor
   * @param theTensor3D a 3D input tensor
   * @return the reduced 2D tensor
   */
  template < typename Derived, size_t order >
  auto inline reduceTo2D( const Fastor::AbstractTensor< Derived, order >& theTensor3D )
  {
    using result_type = typename Derived::result_type;
    return reduceTo2D( result_type( theTensor3D ) );
  }

  /**
   * @brief Helper function to return 3 for any input size_t
   * @param x input size_t
   * @return always returns 3
   */
  constexpr int const3( [[maybe_unused]] size_t x )
  {
    return 3;
  }

  /**
   * @brief Expand a 2D Fastor tensor to a 3D Fastor tensor
   * @tparam dims a pack of DimensionType specifying the conversion from 2D to 3D
   * @tparam T scalar type
   * @tparam dims2D a pack of sizes specifying the dimensions of the 2D Tensor
   * @param theTensor2D a 2D input tensor
   * @return the expanded 3D tensor
   *
   * This function is used to expand a displacement and/or rotation tensor in 2D to a
   * displacement and/or rotation tensor in 3D. The conversion is specified by the
   * pack of DimensionType. For displacements (DimensionType U) the dimension is expanded from 2 to 3,
   * for rotations (DimensionType W) the dimension is expanded from 1 to 3.
   */
  template < typename T, size_t... dims2D >
  auto inline expandTo3D( const Fastor::Tensor< T, dims2D... >& theTensor2D )
  {
    static_assert( ( ( ( dims2D > 0 ) && ( dims2D < 3 ) ) && ... ),
                   "INPUT TENSOR IS NOT A VALID 2D MIXED DISPLACEMENT/ROTATION TENSOR" );

    Fastor::Tensor< double, const3( dims2D )... > theTensor3D( 0.0 );

    theTensor3D( Fastor::fseq < dims2D == 2 ? 0 : 2, dims2D == 2 ? 2 : 3 > ()... ) = theTensor2D;

    return theTensor3D;
  }

  /**
   * @brief Overload of expandTo3D for AbstractTensor inputs
   * @tparam Derived derived scalar type
   * @tparam order order of the tensor
   * @param theTensor2D a 2D input tensor
   * @return the expanded 3D tensor
   */
  template < typename Derived, size_t order >
  auto inline expandTo3D( const Fastor::AbstractTensor< Derived, order >& theTensor2D )
  {
    using result_type = typename Derived::result_type;
    return expandTo3D( result_type( theTensor2D ) );
  }

  /**
   * @brief Multiply a Fastor tensor with a scalar
   * @tparam T scalar type
   * @tparam Rest a pack of sizes specifying the dimensions of the tensor
   * @param tensor a Fastor tensor
   * @param scalar a scalar
   * @return the resulting Fastor tensor
   *
   * @note This function is a workaround for a bug in Fastor (issue #149).
   */
  template < typename T, size_t... Rest >
  Fastor::Tensor< T, Rest... > multiplyFastorTensorWithScalar( Fastor::Tensor< T, Rest... > tensor, T scalar )
  {
    // workaround for fastor bug (issue #149)
    Fastor::Tensor< T, Rest... > out;
    T*                           out_data = out.data();
    T*                           in_data  = tensor.data();

    for ( Fastor::FASTOR_INDEX i = 0; i < tensor.size(); ++i ) {
      out_data[out.get_mem_index( i )] = in_data[tensor.get_mem_index( i )] * scalar;
    }
    return out;
  }

  /** @brief Hardcoded implementation of the Einstein summation for two second order tensors
   * @tparam T scalar type
   * @param A first second order tensor
   * @param B second second order tensor
   * @return the resulting scalar
   *
   * This function computes the Einstein summation for two second order tensors A and B:
   * \f$ C = A_{ij} B_{ij} \f$
   *
   * @note This function is a workaround for cases in which Fastor::to_scalar does not work.
   * This is the case for example when T is Marmot::Math::Differentiation::Automatic::dual.
   */
  template < typename T >
  T einsum_ij_ij_hardcoded( const FastorTensors::Tensor33t< T >& A, const FastorTensors::Tensor33t< T >& B )
  {
    T result( 0.0 );

    for ( int i = 0; i < 3; i++ ) {
      for ( int j = 0; j < 3; j++ ) {
        result += A( i, j ) * B( i, j );
      }
    }

    return result;
  }

  /**
   * @brief Construct a arbitrary type Fastor tensor from a Fastor double tensor
   * @tparam T target scalar type
   * @tparam Rest a pack of sizes specifying the dimensions of the tensor
   * @param in a Fastor tensor of type double
   * @return a Fastor tensor of type T
   */
  template < typename T, size_t... Rest >
  Fastor::Tensor< T, Rest... > fastorTensorFromDoubleTensor( const Fastor::Tensor< double, Rest... >& in )
  {
    return in.template cast< T >();
  }

  /**
   * @brief Construct a arbitrary type Fastor tensor from a Fastor double tensor map
   * @tparam T target scalar type
   * @tparam Rest a pack of sizes specifying the dimensions of the tensor
   * @param in a Fastor tensor map of type double
   * @return a Fastor tensor of type T
   *
   * @note Not Fastor's TensorMap::cast, which calls a get_mem_index that TensorMap does not have (Fastor 0.6).
   */
  template < typename T, size_t... Rest >
  Fastor::Tensor< T, Rest... > fastorTensorFromDoubleTensorMap( const Fastor::TensorMap< double, Rest... >& in )
  {
    Fastor::Tensor< T, Rest... > out;
    T*                           out_data = out.data();
    const double*                in_data  = in.data();
    for ( Fastor::FASTOR_INDEX i = 0; i < in.size(); ++i )
      out_data[out.get_mem_index( i )] = static_cast< T >( in_data[i] );
    return out;
  }

  /**
   * @brief Extract the real part of a Fastor tensor of arbitrary type
   * @tparam T source scalar type
   * @tparam Rest a pack of sizes specifying the dimensions of the tensor
   * @param in a Fastor tensor of type T
   * @return a Fastor tensor of type double
   *
   */
  template < typename T, size_t... Rest >
  Fastor::Tensor< double, Rest... > makeReal( const Fastor::Tensor< T, Rest... >& in )
  {
    return in.template cast< double >();
  }

  /**
   * @brief Construct a Fastor tensor of Marmot::Math::Differentiation::Automatic::dual from a Fastor tensor of
   * arbitrary type
   * @tparam T source scalar type
   * @tparam Rest a pack of sizes specifying the dimensions of the tensor
   * @param in a Fastor tensor of type T
   * @return a Fastor tensor of type Marmot::Math::Differentiation::Automatic::dual
   *
   */
  template < typename T, size_t... Rest >
  Fastor::Tensor< Marmot::Math::Differentiation::Automatic::dual, Rest... > makeDual(
    const Fastor::Tensor< T, Rest... >& in )
  {
    return in.template cast< Marmot::Math::Differentiation::Automatic::dual >();
  }

  /**
   * @brief Construct a Fastor tensor of hyper-dual numbers (HyperDual) from a Fastor double tensor
   * @tparam order order of the hyper-dual numbers
   * @tparam Rest a pack of sizes specifying the dimensions of the tensor
   * @param in a Fastor tensor of type double
   * @return a Fastor tensor of hyper-dual numbers
   *
   */
  template < size_t order, size_t... Rest >
  Fastor::Tensor< Marmot::Math::Differentiation::Automatic::HyperDual< order >, Rest... > makeHigherOrderDual(
    const Fastor::Tensor< double, Rest... >& in )
  {
    return in.template cast< Marmot::Math::Differentiation::Automatic::HyperDual< order > >();
  }

  /**
   * @brief Construct a Fastor tensor of arbitrary type from a Fastor double tensor
   * @tparam T target scalar type
   * @tparam Rest a pack of sizes specifying the dimensions of the tensor
   * @param in a Fastor tensor of type double
   * @return a Fastor tensor of type T
   */
  template < typename T, size_t... Rest >
  Fastor::Tensor< T, Rest... > makeOtherScalarType( const Fastor::Tensor< double, Rest... >& in )
  {
    return in.template cast< T >();
  }

  /**
   * @brief Compute the symmetric part of a second order 3D Fastor tensor
   * @tparam T scalar type
   * @param t a second order Fastor tensor
   * @return the symmetric part of the tensor
   *
   * It actually computes \f$ \text{sym}\, t_ij = 0.5 ( t_{ij} + t_{ji} ) \f$
   */
  template < typename T >
  FastorTensors::Tensor33t< T > symmetric( const FastorTensors::Tensor33t< T >& t )
  {
    const FastorTensors::Tensor33t< T > sym = 0.5 * ( t + Fastor::transpose( t ) );
    return sym;
  }

  /**
   * @brief Compute the deviatoric part of a second order 3D Fastor tensor
   * @tparam T scalar type
   * @param t a second order Fastor tensor
   * @return the deviatoric part of the tensor
   *
   * It actually computes \f$ \text{dev} \, t_{ij} = t_{ij} - \frac{1}{3}t_{kk}\delta_{ij}\f$
   */
  template < typename T >
  FastorTensors::Tensor33t< T > deviatoric( const FastorTensors::Tensor33t< T >& t )
  {
    Eigen::Matrix< T, 3, 3 >            dummy = Eigen::Matrix< T, 3, 3 >::Identity();
    const FastorTensors::Tensor33t< T > I     = FastorTensors::Tensor33t< T >( dummy.data(), Fastor::ColumnMajor );
    const FastorTensors::Tensor33t< T > dev   = t - 1. / 3 * multiplyFastorTensorWithScalar( I, trace( t ) );
    return dev;
  }

  /**
   * @brief Compute the inverse of a minor symmetric fourth order 3D Fastor tensor
   * @tparam T scalar type
   * @param C a minor symmetric fourth order Fastor tensor
   * @return the inverse of the input tensor
   * @note A minor symmetric fourth order tensor is a fourth order tensor that is symmetric with respect to the first
   * and second pair of indices, i.e. \f$ C_{ijkl} = C_{jikl} = C_{ijlk} \f$. It actually computes \f$ C^{-1}_{ijkl} \f$
   * such that \f$ C^{-1}_{ijmn} C_{mnkl} = \delta_{ik}\delta_{jl} \f$ using Mandel notation and Fastor's inverse
   * function for second order tensors.
   */
  FastorTensors::Tensor3333d invertMinorSymmetricFourthOrderTensor( const FastorTensors::Tensor3333d& C );
} // namespace Marmot::Math::Tensors
