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
#include "Marmot/MarmotBulkViscosity.h"
#include "Marmot/MarmotConsistentMass.h"
#include "Marmot/MarmotCriticalTimeStep.h"
#include "Marmot/MarmotElement.h"
#include "Marmot/MarmotElementProperty.h"
#include "Marmot/MarmotEnergyGradientProvider.h"
#include "Marmot/MarmotExceptions.h"
#include "Marmot/MarmotFiniteElement.h"
#include "Marmot/MarmotGeometryElement.h"
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotLowerDimensionalStress.h"
#include "Marmot/MarmotMassLumping.h"
#include "Marmot/MarmotMaterialGeneralGradientEnhancedHypoElastic.h"
#include "Marmot/MarmotMaterialGeneralGradientEnhancedHypoElasticFactory.h"
#include "Marmot/MarmotMaterialGradientEnhancedHypoElasticEnergyTangents.h"
#include "Marmot/MarmotMath.h"
#include "Marmot/MarmotSmallStrainKinematics.h"
#include "Marmot/MarmotStateVarVectorManager.h"
#include "Marmot/MarmotTypedefs.h"
#include "Marmot/MarmotVoigt.h"
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <limits>
#include <memory>
#include <optional>
#include <type_traits>
#include <vector>

namespace Marmot::Discretizations::Elements {

  /**
   * @class Marmot::Discretizations::Elements::GeneralGradientEnhancedDisplacementFiniteElement
   * @tparam nDim Number of spatial dimensions (1, 2, or 3).
   * @tparam nNodes Number of element nodes for the displacement field.
   * @tparam nNonlocalVariables Number of nonlocal variables.
   * @tparam nNonLocalNodes Number of nonlocal element nodes. Usually the order of the nonlocal interpolation is similar
   * or one order lower than the local interpolation, so nNonLocalNodes <= nNodes.
   * @brief General Gradient Enhanced Displacement-based finite element template.
   * @details Uses linearized kinematics (small strains) and supports 1D (uniaxial stress), 2D (plane stress, plane
   * strain and axisymmetric) and 3D formulations via a section assumption. Holds quadrature-point state and
   * delegates constitutive updates to Marmot materials while assembling element
   * residuals and tangents, taking non-local effects into account.
   */
  template < int nDim, int nNodes, int nNonlocalVariables = 1, int nNonLocalNodes = nNodes >
  class GeneralGradientEnhancedDisplacementFiniteElement
    : public Marmot::Discretizations::Elements::Element,
      public Marmot::Discretizations::Elements::EnergyGradientProvider {

  public:
    /**
     * @brief Kinematic section assumption used by the element.
     * @details Controls the kinematics and which constitutive call is performed at quadrature points.
     * - PlaneStress
     * - PlaneStrain
     * - Solid
     * - Axisymmetric: 2D only, \f$r = x_1 \geq 0\f$ and \f$z = x_2\f$, with the hoop strain
     *   \f$\varepsilon_{\theta\theta} = u_r / r\f$; integrated over the full ring, \f$\mathrm{d}V = 2\pi r\,
     *   \mathrm{d}A\f$, also in the Helmholtz equation of the non-local fields.
     * - UniaxialStress: 1D only, and the only section of 1D elements: a bar along \f$x_1\f$ in which all stresses but
     *   \f$\sigma_{11}\f$ vanish (Marmot::Materials::MaterialGradientEnhancedHypoElastic::computeUniaxialStress);
     *   integrated over the cross section, also in the Helmholtz equation of the non-local fields.
     */
    enum SectionType {
      PlaneStress,
      PlaneStrain,
      Solid,
      Axisymmetric,
      UniaxialStress,
    };

    static constexpr int nDofPerNodeU = nDim;
    static constexpr int nDofPerNodeK = nNonlocalVariables;

    static constexpr int sizeLoadVector = nNodes * nDofPerNodeU + nNonLocalNodes * nDofPerNodeK;
    static constexpr int nCoordinates   = nNodes * nDim;

    static constexpr int sizeDoFU = nNodes * nDofPerNodeU;
    static constexpr int sizeDoFK = nNonLocalNodes * nDofPerNodeK;

    Marmot::Discretizations::Elements::GeometryElement< nDim, nNodes >         localGeometryElement;
    Marmot::Discretizations::Elements::GeometryElement< nDim, nNonLocalNodes > nonLocalGeometryElement;

    using ParentGeometryElement = Marmot::Discretizations::Elements::GeometryElement< nDim, nNodes >;
    using JacobianSized         = typename ParentGeometryElement::JacobianSized;
    using NSized                = typename ParentGeometryElement::NSized;
    using dNdXiSized            = typename ParentGeometryElement::dNdXiSized;
    using BSized                = typename ParentGeometryElement::BSized;
    using BSizedAxisymmetric    = typename ParentGeometryElement::BSizedAxisymmetric;
    using XiSized               = typename ParentGeometryElement::XiSized;
    using RhsSized              = Eigen::Matrix< double, sizeLoadVector, 1 >;
    using KeSizedMatrix         = Eigen::Matrix< double, sizeLoadVector, sizeLoadVector >;
    using USizedVector          = Eigen::Matrix< double, sizeDoFU, 1 >;
    using KSizedVector          = Eigen::Matrix< double, sizeDoFK, 1 >;
    using CSized = Eigen::Matrix< double, ParentGeometryElement::voigtSize, ParentGeometryElement::voigtSize >;
    using Voigt  = Eigen::Matrix< double, ParentGeometryElement::voigtSize, 1 >;

    using EnergyTangentProvider = Marmot::Materials::GradientEnhancedHypoElasticEnergyTangentProvider<
      nNonlocalVariables >;

    using ParentGeometryElementK = Marmot::Discretizations::Elements::GeometryElement< nDim, nNonLocalNodes >;
    using JacobianSizedK         = typename ParentGeometryElementK::JacobianSized;
    using NSizedK                = typename ParentGeometryElementK::NSized;
    using dNdXiSizedK            = typename ParentGeometryElementK::dNdXiSized;

    /** Element-level properties (e.g., thickness for 2D, area for 1D). */
    Eigen::Map< const Eigen::VectorXd > elementProperties;
    /** Element label (ID) used for logging and material creation. */
    const int elLabel;

    /** Section assumption applied by this element instance. */
    const SectionType sectionType;
    /**
     * @brief Coefficients of the artificial bulk viscosity, assigned via the named property
     * "bulk viscosity". They default to zero, which is inactive: unless that property is
     * assigned, no viscous stress is formed and the element integrates exactly what it
     * integrated before the device existed.
     */
    Discretizations::Elements::BulkViscosity::Coefficients bulkViscosityCoefficients;

    /**
     * @brief Whether the non-local field is interpolated with the displacement shape functions.
     * @details True for equal-order elements: the same number of nodes on the same geometry gives the
     * same N and dNdX, so the quadrature points store them only once.
     */
    static constexpr bool nonLocalSharesShapeFunctions = nNonLocalNodes == nNodes;

    /// @brief Base of the quadrature point of equal-order elements: nothing to store.
    struct NoNonLocalShapeFunctions {};

    /// @brief Base of the quadrature point of mixed-order elements: the non-local shape functions and their gradients.
    struct NonLocalShapeFunctions {
      /// @brief Shape functions of the non-local field.
      NSizedK NK = NSizedK::Zero();
      /// @brief Gradients of the shape functions of the non-local field with respect to the physical coordinates.
      dNdXiSizedK dNdXK = dNdXiSizedK::Zero();
    };

    /**
     * @brief Data and state associated with a quadrature point.
     * @details Holds parent coordinates, integration weight, Jacobian determinant, shape functions N and their
     * gradients dNdX for the displacement and the non-local field, and a material instance with managed state
     * variables. The strain-displacement B-matrix is not stored: it is mostly zeros, the explicit kernel does not
     * need it, and the implicit kernel forms it on the fly for the tangent blocks. Without it, the data the kernels
     * read per point shrinks from about 5 KB to under 1 KB (GC3D20R), which matters because the element loop is bound
     * by the memory traffic on this data. For equal-order elements, the non-local field shares N and dNdX with the
     * displacement field, see N_K() and dNdX_K(); otherwise they are held by a base class.
     */
    struct QuadraturePoint
      : std::conditional_t< nonLocalSharesShapeFunctions, NoNonLocalShapeFunctions, NonLocalShapeFunctions > {

      const XiSized xi;
      const double  weight;

      /// @brief Determinant of the Jacobian of the geometry mapping.
      double detJ;
      /// @brief Integration weight times detJ times the section factor, see sectionFactorAt().
      double J0xW;
      /// @brief Gradients of the displacement shape functions with respect to the physical coordinates.
      dNdXiSized dNdX;
      /// @brief Displacement shape functions.
      NSized N;

      /**
       * @brief Shape functions of the non-local field.
       * @return N for equal-order elements, else the separately stored non-local shape functions.
       */
      const NSizedK& N_K() const
      {
        if constexpr ( nonLocalSharesShapeFunctions )
          return N;
        else
          return this->NK;
      }

      /**
       * @brief Shape function gradients of the non-local field.
       * @return dNdX for equal-order elements, else the separately stored non-local gradients.
       */
      const dNdXiSizedK& dNdX_K() const
      {
        if constexpr ( nonLocalSharesShapeFunctions )
          return dNdX;
        else
          return this->dNdXK;
      }

      /**
       * @brief The smallest extent of the element at this quadrature point, GeometryElement::smallestElementExtentAt:
       * the smallest physical extent of a quadrilateral or hexahedron, 1 / |grad N|_F of a linear simplex.
       * @details Cached because the artificial bulk viscosity needs it on every explicit increment. The element's nodal
       * coordinates do not change, so the cached value cannot go stale.
       */
      double smallestElementExtent = 0.0;

      /**
       * @brief Wave speed the artificial bulk viscosity is scaled with, cached on first use.
       * @details A current wave speed costs a full constitutive evaluation, which is affordable
       * for the critical time step (asked for rarely) and not per quadrature point per explicit
       * increment. What is cached is the UNDAMAGED speed: the term damps the highest frequency the
       * MESH can carry, which the undamaged material sets, and holding it fixed as the material
       * softens damps slightly harder -- the safe direction here. Empty means "not yet computed": a
       * reference of zero (a material without density or stiffness) is a value like any other and is
       * cached too, so the query is made once per quadrature point whatever the material answers.
       *
       * It is also the reference the optional degradation is measured against (see
       * Marmot::Discretizations::Elements::BulkViscosity::degradationFactor), which is the one case that does
       * ask for the current speed every increment -- hence opt-in through a named property.
       */
      std::optional< double > referenceWaveSpeed;

      /**
       * @brief Manager for per-quadrature-point state variables.
       * @details Provides named accessors to stress \f$\sigma\f$, strain \f$\varepsilon\f$
       * and the material state vector. The layout is [stress(6), strain(6), begin of material state(...)]
       * in 3D Voigt notation.
       */
      class QPStateVarManager : public Marmot::Utilities::StateVarVectorManager {

        /// \hideinitializer
        inline const static auto layout = makeLayout( {
          { .name = "stress", .length = 6 },
          { .name = "strain", .length = 6 },
          { .name = "total strain energy", .length = 1 },
          { .name = "elastic strain energy", .length = 1 },
          { .name = "dissipation", .length = 1 },
          { .name = "begin of material state", .length = 0 },
        } );

      public:
        Marmot::Math::mVector6d       stress;
        Marmot::Math::mVector6d       strain;
        double&                       totalStrainEnergy;
        double&                       elasticStrainEnergy;
        double&                       dissipation;
        Eigen::Map< Eigen::VectorXd > materialStateVars;

        static int getNumberOfRequiredStateVarsQuadraturePointOnly() { return layout.nRequiredStateVars; };

        QPStateVarManager( double* theStateVarVector, int nStateVars )
          : Marmot::Utilities::StateVarVectorManager( theStateVarVector, layout ),
            stress( &find( "stress" ) ),
            strain( &find( "strain" ) ),
            totalStrainEnergy( find( "total strain energy" ) ),
            elasticStrainEnergy( find( "elastic strain energy" ) ),
            dissipation( find( "dissipation" ) ),
            materialStateVars( &find( "begin of material state" ),
                               nStateVars - getNumberOfRequiredStateVarsQuadraturePointOnly() ){};
      };

      std::unique_ptr< QPStateVarManager > managedStateVars;

      std::unique_ptr< Marmot::Materials::MaterialGradientEnhancedHypoElastic< nNonlocalVariables > > material;

      /// The material's energy tangent capability, nullptr if it has none
      const EnergyTangentProvider* energyTangentProvider = nullptr;

      int getNumberOfRequiredStateVarsQuadraturePointOnly()
      {
        return QPStateVarManager::getNumberOfRequiredStateVarsQuadraturePointOnly();
      };

      int getNumberOfRequiredStateVars()
      {
        return getNumberOfRequiredStateVarsQuadraturePointOnly() + material->getNumberOfRequiredStateVars();
      };

      void assignStateVars( double* stateVars, int nStateVars )
      {
        managedStateVars = std::make_unique< QPStateVarManager >( stateVars, nStateVars );
        /* material->assignStateVars( managedStateVars->materialStateVars.data(), */
        /*                            managedStateVars->materialStateVars.size() ); */
      }

      QuadraturePoint( XiSized xi, double weight )
        : xi( xi ), weight( weight ), detJ( 0.0 ), J0xW( 0.0 ), dNdX( dNdXiSized::Zero() ), N( NSized::Zero() ){};
    };

    /// Quadrature points owned by the element (one per integration point).
    std::vector< QuadraturePoint > qps;

    /**
     * @brief Gradient of the n-th non-local field at a quadrature point.
     * @details \f$\partial_\mathbf{x} \knl = \partial_\mathbf{x}\mathbf{N}_k\, \mathbf{\qk}\f$, a nDim x 1 vector.
     * @param qp The quadrature point.
     * @param n Index of the non-local field.
     * @param qK The nodal values of all non-local fields, field-wise.
     */
    Eigen::Matrix< double, nDim, 1 > nonLocalFieldGradientAt( const QuadraturePoint&                  qp,
                                                              int                                     n,
                                                              const Eigen::Ref< const KSizedVector >& qK ) const
    {
      return qp.dNdX_K() * qK.segment( n * nNonLocalNodes, nNonLocalNodes );
    }

    /**
     * @brief Add the residual of the n-th non-local field at a quadrature point.
     * @details \f$\left( \mathbf{N}_k^\mathsf{T} (\knl - \kl) + \partial_\mathbf{x}\mathbf{N}_k^\mathsf{T}\,
     * (c\, \partial_\mathbf{x} \knl) \right) J_0 w\f$, with the gradient of the non-local field
     * \f$\partial_\mathbf{x} \knl = \partial_\mathbf{x}\mathbf{N}_k\, \mathbf{\qk}\f$ formed first: this costs
     * O(nNodes) per point, whereas the equivalent
     * \f$(\partial_\mathbf{x}\mathbf{N}_k^\mathsf{T}\,\partial_\mathbf{x}\mathbf{N}_k)\, \mathbf{\qk}\f$ forms a nNodes
     * x nNodes matrix first.
     * @param fK_n The residual block of the n-th non-local field.
     * @param qp The quadrature point.
     * @param n Index of the non-local field.
     * @param K_n The interpolated non-local field at the quadrature point.
     * @param res The material response, providing the local counterpart and the gradient coefficient.
     * @param qK The nodal values of all non-local fields, field-wise.
     */
    void addNonLocalResidualAt(
      Eigen::Ref< Eigen::Matrix< double, nNonLocalNodes, 1 > >                                               fK_n,
      const QuadraturePoint&                                                                                 qp,
      int                                                                                                    n,
      double                                                                                                 K_n,
      const typename Marmot::Materials::MaterialGradientEnhancedHypoElastic< nNonlocalVariables >::response& res,
      const Eigen::Ref< const KSizedVector >&                                                                qK ) const
    {
      const Eigen::Matrix< double, nDim, 1 > dK_dX = nonLocalFieldGradientAt( qp, n, qK );

      fK_n += ( qp.N_K().transpose() * ( K_n - res.KLocal( n ) ) + qp.dNdX_K().transpose() * ( res.c( n ) * dK_dX ) ) *
              qp.J0xW;
    }

    /**
     * @brief Construct element with ID, quadrature rule and section assumption.
     * @param elementID Unique element label.
     * @param quadratureRule Quadrature rule: family and degree of exactness.
     * @param sectionType Section assumption (1D/2D/3D).
     * @throws std::invalid_argument for an axisymmetric section with nDim other than 2, and unless 1D elements and the
     * uniaxial stress section go together.
     */
    GeneralGradientEnhancedDisplacementFiniteElement(
      int                                                   elementID,
      Discretizations::Elements::Quadrature::QuadratureRule quadratureRule,
      SectionType                                           sectionType );

    /** @brief Total number of required state variables for this element (sum over all quadrature points). */
    int getNumberOfRequiredStateVars() override;

    /** @brief Node-level fields exposed by the element. Returns ["displacement", "nonlocal field", "strain symmetric"]
     * for the respective nodes. */
    std::vector< std::vector< std::string > > getNodeFields() override;

    /** @brief The permutation pattern for the residual vector and the stiffness matrix to aggregate all entries in
     * order to resemble the defined fields nodewise.  */
    std::vector< int > getDofIndicesPermutationPattern() override;

    /** @brief Number of nodes of this element type. */
    int getNNodes() override { return nNodes; }

    /** @brief Number of spatial dimensions. */
    int getNSpatialDimensions() override { return nDim; }

    /** @brief Number of degrees of freedom per element. */
    int getNDofPerElement() override { return sizeLoadVector; }

    /** @brief Geometric shape of the element (as reported by the local geometry element). */
    std::string getElementShape() override { return localGeometryElement.getElementShape(); }

    /** @brief Map the provided element state vector to all quadrature points. */
    void assignStateVars( double* stateVars, int nStateVars ) override;

    /** @brief Assign element properties (e.g., thickness in 2D, area in 1D). */
    void assignProperty( const Marmot::Discretizations::ElementProperties& marmotElementProperty ) override;

    /** @brief Assign material section and instantiate per-quadrature-point materials. */
    void assignProperty( const Marmot::Discretizations::MaterialSection& marmotElementProperty ) override;

    /**
     * @brief Assign a named element property.
     * @param propertyName Either "bulk viscosity" or "bulk viscosity damage degradation".
     * @param properties For "bulk viscosity": the two dimensionless coefficients \f$b_1\f$
     *        (linear) and \f$b_2\f$ (quadratic), in that order. For "bulk viscosity damage
     *        degradation": the single exponent \f$n\f$ of the optional degradation with the
     *        material's loss of stiffness.
     * @param nProperties Number of values behind that pointer: 2 for "bulk viscosity", 1 for
     *        "bulk viscosity damage degradation".
     * @throws std::invalid_argument if the name is not understood, if the count does not match
     *         what the property expects, or if a coefficient is negative.
     * @note The micro-inertia of the non-local field was an element property here and is now a
     *       MATERIAL one -- see Marmot::Materials::MaterialGradientEnhancedHypoElastic::getNonlocalMicroInertia().
     *       It is inseparable from the non-local viscosity, which has always been a material
     *       property: the two are one parameter, bounded by \f$m_k \le \eta^2/4\f$, and that bound
     *       is checkable only where both are visible. The retired name is deliberately not
     *       accepted here, so a deck still assigning it fails loudly rather than running
     *       parabolically while its author believes otherwise.
     */
    void assignProperty( const std::string& propertyName, const double* properties, int nProperties ) override;

    /** @brief The named properties this element understands. */
    std::vector< std::string > getPropertyNames() const override;

    /** @brief Provide nodal coordinates to local and non-local geometry elements. */
    void assignNodeCoordinates( const double* coordinates ) override;

    /**
     * @brief Precompute geometry-related quantities at quadrature points (detJ, J0xW, N, dNdX, and N_K, dNdX_K if they
     * differ).
     * @details \f$J_0 w = w \det\mathbf{J}\, s(\boldsymbol{\xi})\f$ with the section factor of sectionFactorAt().
     * @throws std::invalid_argument for an axisymmetric section with a node at \f$r < -10^{-12} h\f$, \f$h\f$ the
     * diagonal of the element's bounding box, or a quadrature point at \f$r \leq 0\f$; for a 1D element without a
     * positive cross section (sectionFactorAt()).
     */
    void initializeYourself() override;

    /**
     * @brief Factor between the volume and the reference area or length of the element at @p xi.
     * @param xi Parametric coordinates.
     * @return The cross section (uniaxial stress), the thickness (plane stress and plane strain),
     * \f$2\pi r(\boldsymbol{\xi})\f$ (axisymmetric), or 1 (solid).
     * @throws std::invalid_argument for a 1D element without a positive cross section.
     */
    double sectionFactorAt( const XiSized& xi ) const;

    /**
     * @brief Initialize state or materials.
     * @param state MarmotMaterialInitialization, GeostaticStress or MarmotMaterialStateVars.
     * @param values For GeostaticStress: [sigmaY(z1), y1, sigmaY(z2), y2, kx, kz].
     * @throws std::invalid_argument for a geostatic stress of a 1D element and for unsupported states.
     */
    void setInitialConditions( StateTypes state, const double* values ) override;

    /**
     * @brief Assemble distributed surface loads on a boundary face.
     * @details Pressure contributions are integrated on the boundary \f$\Gamma_e\f$:
     * \f[
     * \mathbf{\fextp} = - \int_{\Gamma_e} p\, \mathbf{N}^\mathsf{T} \mathbf{n}\, \mathrm{d}\Gamma\, .
     * \f]
     * Axisymmetric elements integrate over the ring, \f$\mathrm{d}\Gamma = 2\pi r\, \mathrm{d}s\f$.
     * @param loadType Pressure.
     * @param P Element RHS contribution (accumulated).
     * @param K Optional stiffness contribution (unused).
     * @param elementFace Boundary face index.
     * @param load Pressure magnitude or traction vector (size nDim).
     * @param QTotal Total DOF vector (unused).
     * @param time Current time data forwarded to materials.
     * @param dT Time increment.
     */
    void computeDistributedLoad( Marmot::Discretizations::Elements::Element::DistributedLoadTypes loadType,
                                 double*                                                          P,
                                 double*                                                          K,
                                 int                                                              elementFace,
                                 const double*                                                    load,
                                 const double*                                                    QTotal,
                                 double                                                           time,
                                 double                                                           dT ) override;

    /**
     * @brief Assemble body force contribution.
     * @details Integrates \f$\mathbf{\fextb} = \int_{\Omega_e} \mathbf{N}^\mathsf{T} \mathbf{f}\,
     * \mathrm{d}\Omega\f$.
     */
    void computeBodyForce( double* P,
                           double* K,

                           const double* load,
                           const double* QTotal,
                           double        time,
                           double        dT ) override;

    /**
     * @brief Compute internal force and consistent tangent stiffness.
     * @details Uses the small-strain relation \f$\Delta \eps = \mathbf{B}\, \Delta \mathbf{\qu}\f$,
     * interpolates the non-local variables as \f$ \knl = \Nk\, \mathbf{\qk}\f$. Internal forces and consistent tangents
     * are evaluated by Gauss quadrature:
     * \f[
     * \mathbf{K}_e = \begin{bmatrix} \mathbf{K}_{uu} & \mathbf{K}_{uk} \\ \mathbf{K}_{ku} & \mathbf{K}_{kk}
     * \end{bmatrix},\qquad
     * \mathbf{\fuint} = \sum_{qp} \mathbf{B}^\mathsf{T}\, \sig\, J_0\, w_{qp}\, .
     * \f]
     * \f[
     * \mathbf{\fk} = \sum_{qp} \left (\mathbf{\Nk}^\mathsf{T}\, \knl\, + c\, \partial_\mathbf{x}
     * \mathbf{\Nk}^\mathsf{T}\,\partial_\mathbf{x} \mathbf{\Nk}\, \mathbf{\qk} - \mathbf{\Nk}^\mathsf{T}\, \kl \right )
     * J_0\, w_{qp} \, .
     * \f]
     * The stiffness submatrices are evaluated using the following expressions:
     * \f[
     * \mathbf{K}_e = \begin{bmatrix} \mathbf{K}_{uu} & \mathbf{K}_{uk} \\ \mathbf{K}_{ku} & \mathbf{K}_{kk}
     * \end{bmatrix},\qquad
     * \mathbf{\fuint} = \sum_{qp} \mathbf{B}^\mathsf{T}\, \sig\, J_0\, w_{qp}\, .
     * \f]
     * \f[
     * \mathbf{\fk} = \sum_{qp} \left (\mathbf{\Nk}^\mathsf{T}\, \knl\, + c\, \partial_\mathbf{x}
     * \mathbf{\Nk}^\mathsf{T}\,\partial_\mathbf{x} \mathbf{\Nk}\, \mathbf{\qk} - \mathbf{\Nk}^\mathsf{T}\, \kl \right )
     * J_0\, w_{qp} \, .
     * \f]
     * Axisymmetric elements use the 4-row operator (rr, zz, \f$\theta\theta\f$, rz) with the hoop row
     * \f$N_i / r\f$, see Spatial2D::Axisymmetric::BFromPlanarB(), and \f$J_0 w\f$ includes \f$2\pi r\f$.
     * If pNewdT<1, the routine returns early to signal time step reduction.
     * @param QTotal Total displacement vector in field-wise format: \f$\mathbf{q} = [\mathbf{\qu},
     * \mathbf{\qk}]^\mathsf{T}\f$.
     * @param dQ Incremental displacement.
     * @param Pe Internal force vector (accumulated).
     * @param Ke Tangent stiffness matrix (accumulated).
     * @param time Time data forwarded to materials.
     * @param dT Time increment.
     */
    void computeKernels( const double* QTotal, const double* dQ, double* Pe, double* Ke, double time, double dT )
      override;

    /**
     * @brief Compute internal force without tangents.
     * @details Uses the small-strain relation \f$\Delta \eps = \mathbf{B}\, \Delta \mathbf{\qu}\f$, which in the
     * plane and solid sections is evaluated as the symmetric part of the displacement gradient, without forming B (see
     * Discretizations::Elements::SmallStrain::strainIncrement() and addInternalForce()); the axisymmetric section forms
     * its 4-row operator, see computeKernels(). Interpolates the non-local
     * variables as \f$ \knl = \Nk\, \mathbf{\qk}\f$. Internal forces are evaluated by Gauss quadrature: \f[
     * \mathbf{\fk} = \sum_{qp} \left (\mathbf{\Nk}^\mathsf{T}\, \knl\, + c\, \partial_\mathbf{x}
     * \mathbf{\Nk}^\mathsf{T}\,\partial_\mathbf{x} \mathbf{\Nk}\, \mathbf{\qk} - \mathbf{\Nk}^\mathsf{T}\, \kl \right )
     * J_0\, w_{qp} \, . \f] If pNewdT<1, the routine returns early to signal time step reduction.
     * @param QTotal Total displacement vector in field-wise format: \f$\mathbf{q} = [\mathbf{\qu},
     * \mathbf{\qk}]^\mathsf{T}\f$.
     * @param dQ Incremental displacement.
     * @param Pe Internal force vector (accumulated).
     * @param time Time data forwarded to materials.
     * @param dT Time increment.
     */
    void computeKernelsExplicit( const double* QTotal, const double* dQ, double* Pe, double time, double dT ) override;
    /**
     * @brief Compute consistent mass matrix using material density.
     * @details \f$\mathbf{M}_e = \sum_{p} \rho\, \mathbf{N}^\mathsf{T}\mathbf{N}\, J_0 w\f$ on the
     * displacement block and the micro-inertia \f$m_k\, \mathbf{N}_k^\mathsf{T}\mathbf{N}_k\, J_0 w\f$ on
     * the non-local block, over the points \f$p\f$ of the full Gauss rule of the element's shape,
     * also for a reduced-integration element, whose own rule would leave the mass rank-deficient;
     * density and micro-inertia are taken from the nearest quadrature point of the element. See
     * Marmot::Discretizations::Elements::ConsistentMass.
     */
    void computeConsistentInertia( double* M ) override;

    /**
     * @brief Compute the lumped (diagonal) mass matrix.
     * @details Uses the manifold-based lumping scheme according to
     * Yang, Zheng & Sivaselvan (2017) "A rigorous and unified mass lumping scheme for higher-order
     * elements", CMAME 319, 491-514. The hexa20 weight the derivation below yields is the split
     * assessed by Duczek & Gravenkamp (2019) "Critical assessment of different mass lumping schemes
     * for higher order serendipity finite elements", CMAME 350, 836-897.
     * The lumped mass entries are computed using a weighted shape function
     * \f$\hat{N} = w\,N + (1-w)\,N_\mathrm{lin}\f$,
     * where \f$N\f$ is the high-order shape function and \f$N_\mathrm{lin}\f$ is the corresponding
     * linear (corner-node) shape function on the same element.
     *
     * The blend weight \f$w\f$ cannot be a constant, which is the subtlety here. A corner node's
     * lumped mass is \f$w S^{N}_i + (1-w) S^{\mathrm{lin}}_i\f$, and for a serendipity element
     * \f$S^{N}_i < 0 < S^{\mathrm{lin}}_i\f$, so positivity requires
     * \f[ w < w_\mathrm{max} = \min_i \frac{S^{\mathrm{lin}}_i}{S^{\mathrm{lin}}_i - S^{N}_i}. \f]
     * That limit is element-dependent: \f$0.75\f$ for a quad8, but exactly \f$0.50\f$ for a
     * hexa20, where a hard-coded \f$\tfrac{1}{2}\f$ therefore sits precisely on the boundary and
     * yields an exactly zero corner mass for any regular (affinely-mapped) element.
     *
     * The weight is therefore derived per element by
     * Marmot::Discretizations::Elements::MassLumping::manifoldBlendWeight(), which returns
     * \f$w = \min(\tfrac{1}{2}, \tfrac{2}{3}\,w_\mathrm{max})\f$: exactly \f$\tfrac{1}{2}\f$
     * wherever that is safe -- every 2D serendipity element, and every linear element, where the
     * result does not depend on \f$w\f$ at all -- and \f$\tfrac{1}{3}\f$ for a hexa20. It
     * reproduces -- analytically, and to rounding in floating point -- the values a
     * per-element-type special case would give, without needing one; the critical time step
     * reads the lumped mass from this function, so the two cannot disagree.
     *
     * @note The element total is independent of \f$w\f$: the blend only moves mass between the
     * corner and the remaining nodes. An incorrect weight therefore leaves the element mass, and
     * hence the model mass, perfectly correct -- and is invisible to any check on totals.
     *
     * @note The non-local block reports the micro-inertia the MATERIAL provides through
     * Marmot::Materials::MaterialGradientEnhancedHypoElastic::getNonlocalMicroInertia(), weighted with
     * the same scheme -- zero for a non-local variable whose material gives none, which is how the
     * solver tells a second-order non-local field from a first-order one. The viscosity that
     * integrates a first-order field, and that damps a second-order one, comes from the same
     * material and is reported separately by computeLumpedDamping().
     */
    void computeLumpedInertia( double* M ) override;

    /**
     * @brief Compute the lumped (diagonal) damping of the non-local degrees of freedom.
     * @param[out] C Diagonal of the lumped damping, in the element's dof order.
     * @details Zero on the displacement block; the non-local block carries the material's
     * non-local viscosity, weighted exactly as computeLumpedInertia() weights that block, since
     * the critical time step is read off both distributions together. Reported unconditionally,
     * with or without a micro-inertia: it integrates a first-order field on its own and damps a
     * second-order one.
     */
    void computeLumpedDamping( double* C ) override;

    /**
     * @brief Compute the critical time step for explicit dynamics.
     * @param[out] criticalTimeStep Computed critical time step.
     * @param[in] QTotal Total (current) degrees of freedom of the element.
     * @details The displacement field's limit is the element's own eigenvalue bound \f$2 / \omega_{\max}\f$, from
     * the strain operator the element integrates with (the axisymmetric one with its hoop row) and the displacement
     * block of the lumped mass computeLumpedInertia() assembles, for an isotropic material with the largest P-wave
     * modulus \f$\rho c^2\f$ of the quadrature points; see Marmot::Discretizations::Elements::CriticalTimeStep. It
     * holds for every element order and quadrature rule.
     *
     * @details Where the non-local field carries a micro-inertia the returned increment is the
     * minimum of the mechanical estimate above and the non-local field's own limit. That one is
     * NOT an \f$l/c\f$ estimate: it is a Gershgorin bound on the largest eigenvalue of
     * \f$\mathbf{M}_k^{-1}\mathbf{K}_k\f$, built from the micro-inertia that is actually
     * assembled and from both parts of the non-local operator -- the reaction term and the
     * Laplacian. Both matter. Dropping the reaction term loses the ceiling the field has on a mesh
     * coarser than its own internal length, and using \f$h/c_k\f$ with the continuum wave speed
     * \f$c_k = \sqrt{c/m_k}\f$ overestimates the limit by the square root of the discrete
     * Laplacian's eigenvalue constant, roughly a factor of two to three for a hexahedron. The
     * damping the non-local viscosity provides is accounted for by the usual central-difference
     * factor \f$\sqrt{1+\zeta^2}-\zeta\f$, which only ever lowers the result.
     *
     * The bound is an upper bound on the eigenvalue and therefore a lower bound on the increment,
     * i.e. it errs safe. It is tight exactly where it has to be, on the Laplacian part that
     * dominates once the element is smaller than the internal length; on the reaction part it is
     * loose by up to a factor of three in the eigenvalue, which costs nothing there because that
     * part is then negligible.
     */
    void computeCriticalTimeStepForExplicitDynamics( double& criticalTimeStep, const double* QTotal ) override;

    /**
     * @brief Compute the internal energy of the element by summing the strain energy contributions from all quadrature
     * points.
     * @param internalEnergy Output parameter for the computed internal energy.
     */
    void computeInternalEnergy( double& internalEnergy ) override;

    /**
     * @brief Assign the arrays computeKernels() writes the energy gradients to, see EnergyGradientProvider.
     * @param dElasticEnergy_dQ Gradient of the elastic energy; nullptr, together with @p dDissipation_dQ, stops it.
     * @param dDissipation_dQ Gradient of the dissipation.
     * @details Supported for all sections (uniaxial stress, plane stress, plane strain, axisymmetric and solid) with a
     * material that is a Marmot::Materials::GradientEnhancedHypoElasticEnergyTangentProvider. In plane stress and
     * uniaxial stress, the energy tangents are condensed with the free strains
     * (Marmot::ContinuumMechanics::ReducedStress).
     */
    void assignEnergyGradientOutput( double* dElasticEnergy_dQ, double* dDissipation_dQ ) override;

  protected:
    /**
     * @brief Access a named state view at a quadrature point.
     * @note Using "sdv" returns the raw material state vector and is deprecated.
     */
    Marmot::Utilities::StateView getStateViewAtQuadraturePoint( const std::string& stateName, int qpNumber ) override
    {
      const auto& qp = qps[qpNumber];

      if ( stateName == "sdv" ) {
        Marmot::Utilities::Journal::warningToMSG(
          Marmot::Utilities::MakeString()
          << __PRETTY_FUNCTION__ << " on 'sdv' is discouraged and deprecated, please use precise state name" );
        return { qp.managedStateVars->materialStateVars.data(),
                 static_cast< int >( qp.managedStateVars->materialStateVars.size() ) };
      }

      if ( qp.managedStateVars->contains( stateName ) ) {
        return qp.managedStateVars->getStateView( stateName );
      }
      else {
        return qp.material->getStateView( stateName, qp.managedStateVars->materialStateVars.data() );
      }
    }

  public:
    /** @brief Get physical coordinates at the element center. */
    std::vector< double > getCoordinatesAtCenter() override;

    /** @brief Get physical coordinates at each quadrature point. */
    std::vector< std::vector< double > > getCoordinatesAtQuadraturePoints() override;

    /** @brief Number of quadrature points of this element. */
    int getNumberOfQuadraturePoints() override;

  private:
    /// Outputs of the energy gradients, see assignEnergyGradientOutput()
    double* dElasticEnergy_dQOutput = nullptr;
    double* dDissipation_dQOutput   = nullptr;

    /**
     * @brief Throws std::invalid_argument unless the materials of all quadrature points provide energy tangents
     * (Marmot::Materials::GradientEnhancedHypoElasticEnergyTangentProvider).
     */
    void checkEnergyGradientSupport() const;

    /// @brief Response of the material at a quadrature point.
    using MaterialResponse = typename Marmot::Materials::MaterialGradientEnhancedHypoElastic<
      nNonlocalVariables >::response;
    /// @brief Algorithmic tangents of the material at a quadrature point.
    using MaterialTangents = typename Marmot::Materials::MaterialGradientEnhancedHypoElastic<
      nNonlocalVariables >::tangents;
    /// @brief Values of the non-local fields at a quadrature point.
    using NonlocalValues = Eigen::Vector< double, nNonlocalVariables >;

    /**
     * @brief Internal force, and the tangent if requested, of all quadrature points; shared by computeKernels() and
     * computeKernelsExplicit().
     * @param QTotal Total degrees of freedom, field-wise.
     * @param dQ Incremental degrees of freedom, field-wise.
     * @param Pe Internal force vector (accumulated).
     * @param Ke Tangent stiffness matrix (accumulated), nullptr for the explicit update.
     * @param time Time data forwarded to materials.
     * @param dT Time increment.
     */
    void integrateInternalForce( const double* QTotal,
                                 const double* dQ,
                                 double*       Pe,
                                 double*       Ke,
                                 double        time,
                                 double        dT );

    /**
     * @brief Material update and integration at one quadrature point, for every section, implicit and explicit.
     * @tparam nComponents Strain components of the section: 3 (plane), 4 (axisymmetric), 6 (solid).
     * @param qp The quadrature point.
     * @param B Strain operator of the section. The axisymmetric section always needs it; the plane and solid sections
     * evaluate the strain and the internal force from dNdX and need it for the tangent only, so it may be nullptr in
     * the explicit update.
     * @param QTotal Total degrees of freedom, field-wise.
     * @param dQ Incremental degrees of freedom, field-wise.
     * @param Pe Internal force vector (accumulated).
     * @param Ke Tangent stiffness matrix (accumulated), nullptr for the explicit update.
     * @param energyGradients Whether the energy gradients are accumulated into the assigned outputs.
     * @param time Time data forwarded to materials.
     * @param dT Time increment.
     */
    template < ContinuumMechanics::Voigt::VoigtSize nComponents >
    void integrateQuadraturePoint( QuadraturePoint&                                      qp,
                                   const Eigen::Matrix< double, nComponents, sizeDoFU >* B,
                                   const double*                                         QTotal,
                                   const double*                                         dQ,
                                   double*                                               Pe,
                                   double*                                               Ke,
                                   bool                                                  energyGradients,
                                   double                                                time,
                                   double                                                dT );

    /**
     * @brief Static condensation of the free strains of a reduced stress state, see
     * Marmot::ContinuumMechanics::ReducedStress: from \f$\Delta\sigma_f = 0\f$, \f$\Delta\varepsilon_f =
     * \frac{\partial \varepsilon_f}{\partial \varepsilon_p} \Delta\varepsilon_p + \frac{\partial
     * \varepsilon_f}{\partial \knl} \Delta\knl\f$; plane stress: \f$p = \{11, 22, 12\}\f$, \f$f = \{33, 13,
     * 23\}\f$; uniaxial stress: \f$p = \{11\}\f$, \f$f = \{22, 33, 12, 13, 23\}\f$.
     * @details Afterwards the derivatives with respect to the strain (stress, local driving variables and, if
     * requested, energy densities) are the total derivatives with respect to the prescribed strain, stored at the
     * prescribed components with zeros elsewhere; the derivatives with respect to the non-local fields include the
     * free strains.
     * @tparam nP Number of prescribed components.
     * @tparam nF Number of stress-free components.
     * @param tan The material tangents after the reduced stress update.
     * @param energyTan The energy tangents after the reduced stress update.
     * @param energyGradients Whether the energy tangents are condensed too.
     * @param p The prescribed components.
     * @param f The stress-free components.
     */
    template < std::size_t nP, std::size_t nF >
    static void condenseFreeStrains( MaterialTangents&                               tan,
                                     typename EnergyTangentProvider::energyTangents& energyTan,
                                     bool                                            energyGradients,
                                     const std::array< int, nP >&                    p,
                                     const std::array< int, nF >&                    f );

    /**
     * @brief Block of the 3D tangent carried by the section.
     * @tparam nComponents Strain components of the section.
     * @param C Tangent in 3D Voigt notation; in plane stress and uniaxial stress after condenseFreeStrains().
     * @return The section block.
     */
    template < ContinuumMechanics::Voigt::VoigtSize nComponents >
    static Eigen::Matrix< double, nComponents, nComponents > sectionTangent( const Marmot::Math::Matrix6d& C );

    /**
     * @brief Artificial bulk viscous stress at a quadrature point, see
     * Marmot::Discretizations::Elements::BulkViscosity.
     * @param qp The quadrature point, after its material update.
     * @param res The updated material response.
     * @param K The non-local fields at the quadrature point.
     * @param volumetricStrainIncrement Trace of the strain increment.
     * @param dT Time increment.
     * @return The viscous stress added to the normal components.
     */
    double bulkViscousStress( QuadraturePoint&        qp,
                              const MaterialResponse& res,
                              const NonlocalValues&   K,
                              double                  volumetricStrainIncrement,
                              double                  dT );

    /**
     * @brief Radius \f$r = x_1\f$ of a point of the element.
     * @param xi Parametric coordinates.
     * @return The radius.
     */
    double radiusAt( const XiSized& xi ) const;

    /**
     * @brief Axisymmetric strain operator, rows (rr, zz, \f$\theta\theta\f$, rz): the planar operator with the hoop
     * row \f$N_i / r\f$, see Spatial2D::Axisymmetric::BFromPlanarB().
     * @param qp The quadrature point.
     * @return The operator.
     */
    BSizedAxisymmetric axisymmetricB( const QuadraturePoint& qp ) const;
  };

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    GeneralGradientEnhancedDisplacementFiniteElement(
      int                                                   elementID,
      Discretizations::Elements::Quadrature::QuadratureRule quadratureRule,
      SectionType                                           sectionType )
    : elementProperties( nullptr, 0 ), elLabel( elementID ), sectionType( sectionType )
  {
    if constexpr ( nDim != 2 )
      if ( sectionType == SectionType::Axisymmetric )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": the axisymmetric section is two-dimensional." );

    if ( ( nDim == 1 ) != ( sectionType == SectionType::UniaxialStress ) )
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": element " << elementID
                                   << ": the uniaxial stress section is the section of one-dimensional elements." );

    for ( const auto& qpInfo :
          Discretizations::Elements::Quadrature::getQuadraturePoints( localGeometryElement.referenceDomain,
                                                                      quadratureRule ) ) {
      qps.emplace_back( qpInfo.xi, qpInfo.weight );
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  int GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    getNumberOfRequiredStateVars()
  {
    return qps[0].getNumberOfRequiredStateVars() * static_cast< int >( qps.size() );
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    assignStateVars( double* stateVars, int nStateVars )
  {
    const int nQpStateVars = nStateVars / static_cast< int >( qps.size() );

    for ( size_t i = 0; i < qps.size(); i++ ) {
      auto&   qp          = qps[i];
      double* qpStateVars = stateVars + ( i * nQpStateVars );
      qp.assignStateVars( qpStateVars, nQpStateVars );
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    assignProperty( const Marmot::Discretizations::ElementProperties& elementPropertiesInfo )
  {
    new ( &elementProperties ) Eigen::Map< const Eigen::VectorXd >( elementPropertiesInfo.elementProperties,
                                                                    elementPropertiesInfo.nElementProperties );
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    assignProperty( const Marmot::Discretizations::MaterialSection& section )
  {
    using MaterialPointer = std::unique_ptr<
      Marmot::Materials::MaterialGradientEnhancedHypoElastic< nNonlocalVariables > >;

    // the new materials replace the current ones only once all of them are accepted
    std::vector< MaterialPointer > materials;
    materials.reserve( qps.size() );
    for ( size_t i = 0; i < qps.size(); i++ ) {
      MaterialPointer material( Marmot::Registry::MaterialGradientEnhancedHypoElasticFactory<
                                nNonlocalVariables >::createMaterial( section.materialName,
                                                                      section.materialProperties,
                                                                      section.nMaterialProperties,
                                                                      elLabel ) );

      if ( dElasticEnergy_dQOutput && !dynamic_cast< const EnergyTangentProvider* >( material.get() ) )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": element " << elLabel
                                     << ": the material provides no energy tangents "
                                        "(Marmot::Materials::GradientEnhancedHypoElasticEnergyTangentProvider), but "
                                        "energy gradient outputs are assigned; the element keeps its material." );

      materials.push_back( std::move( material ) );
    }

    for ( size_t i = 0; i < qps.size(); i++ ) {
      qps[i].material              = std::move( materials[i] );
      qps[i].energyTangentProvider = dynamic_cast< const EnergyTangentProvider* >( qps[i].material.get() );
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    assignProperty( const std::string& propertyName, const double* properties, int nProperties )
  {
    if ( propertyName == "bulk viscosity" ) {
      if ( nProperties != 2 )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__
                                     << ": the named property 'bulk viscosity' takes exactly "
                                        "2 values, the linear coefficient b1 and the quadratic coefficient b2, but "
                                     << nProperties << " were given." );

      /* Validated BEFORE anything is committed, so a rejected assignment leaves the element as it
       * was. Non-finite values are rejected alongside negative ones: every comparison against a
       * NaN is false, so a NaN would pass a `< 0.0` test and propagate into the viscous stress.
       */
      if ( !std::isfinite( properties[0] ) || !std::isfinite( properties[1] ) )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__
                                     << ": both bulk viscosity coefficients must be finite numbers." );

      if ( properties[0] < 0.0 || properties[1] < 0.0 )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__
                                     << ": both bulk viscosity coefficients must be non-negative, a negative one "
                                        "would feed energy into the solution rather than remove it." );

      /* Artificial bulk viscosity is a NUMERICAL device, so it is an element property and not a
       * material one: the same concrete integrated implicitly needs none of it, and two meshes of
       * the same material may want different amounts. Both coefficients are dimensionless; see
       * Marmot::Discretizations::Elements::BulkViscosity for what they multiply.
       */
      bulkViscosityCoefficients.linear    = properties[0];
      bulkViscosityCoefficients.quadratic = properties[1];
    }
    else if ( propertyName == "bulk viscosity damage degradation" ) {
      if ( nProperties != 1 )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__
                                     << ": the named property 'bulk viscosity damage degradation' takes exactly "
                                        "1 value, the exponent n of (c/c_0)^n, but "
                                     << nProperties << " were given." );

      /* Opt-in and separate from 'bulk viscosity' itself, so switching it on does not disturb the
       * coefficients: it costs a constitutive evaluation per quadrature point per increment. See
       * BulkViscosity::degradationFactor for the exponent, and for what it degrades with -- the
       * current tangent, not a damage variable.
       */
      if ( !std::isfinite( properties[0] ) )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__
                                     << ": the bulk viscosity damage degradation exponent must be a finite number; a "
                                        "NaN passes every ordering test and would silently disable the option." );

      if ( properties[0] < 0.0 )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__
                                     << ": the bulk viscosity damage degradation exponent must be non-negative, a "
                                        "negative one would AMPLIFY the viscous stress as the material fails." );

      bulkViscosityCoefficients.degradation = properties[0];
    }
    else if ( propertyName == "nonlocal micro inertia" ) {
      /* Retired, and rejected rather than ignored. It is now a MATERIAL property, because it is
       * inseparable from the non-local viscosity, which always was one: m_k <= eta^2/4 is the
       * condition for the zeroth-order reaction mode not to ring, and neither side could check it
       * while the two lived at different levels of the stack.
       *
       * A deck that still assigns it here must fail, not be ignored: ignoring it would leave the
       * non-local field FIRST order in time -- integrated by its viscosity, with a critical time step
       * falling off as h^2 and nothing checking it -- while the deck's author reads the property in
       * their own input file and believes the field is hyperbolic.
       */
      throw std::
        invalid_argument( Marmot::Utilities::MakeString()
                          << __PRETTY_FUNCTION__
                          << ": 'nonlocal micro inertia' is no longer an element property. It is now a material "
                             "property, alongside the non-local viscosity it is bounded by (m_k <= eta^2/4): give it "
                             "to the material instead of to the element set." );
    }
    else {
      Marmot::Discretizations::Elements::Element::assignProperty( propertyName, properties, nProperties );
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  std::vector< std::string > GeneralGradientEnhancedDisplacementFiniteElement< nDim,
                                                                               nNodes,
                                                                               nNonlocalVariables,
                                                                               nNonLocalNodes >::getPropertyNames()
    const
  {
    return { "bulk viscosity", "bulk viscosity damage degradation" };
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  std::vector< std::vector< std::string > > GeneralGradientEnhancedDisplacementFiniteElement<
    nDim,
    nNodes,
    nNonlocalVariables,
    nNonLocalNodes >::getNodeFields()
  {
    using namespace std;

    static const vector< vector< string > > nodeFields = [] {
      vector< vector< string > > fields;
      for ( int i = 0; i < nNodes; i++ ) {
        fields.push_back( vector< string >() );
        fields[i].push_back( "displacement" );
        if ( i < nNonLocalNodes ) {
          if constexpr ( nNonlocalVariables == 6 )
            fields[i].push_back( "strain symmetric" );
          else {
            fields[i].push_back( "nonlocal damage" );
            for ( int j = 1; j < nNonlocalVariables; j++ )
              fields[i].push_back( "nonlocal damage " + to_string( j + 1 ) );
          }
        }
      }
      return fields;
    }();
    return nodeFields;
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  std::vector< int > GeneralGradientEnhancedDisplacementFiniteElement<
    nDim,
    nNodes,
    nNonlocalVariables,
    nNonLocalNodes >::getDofIndicesPermutationPattern()
  {
    static const std::vector< int > permutationPattern = [] {
      std::vector< int > pattern;
      for ( int i = 0; i < nNodes; i++ )
        for ( int j = 0; j < nDim; j++ )
          pattern.push_back( i * nDim + nNonlocalVariables * ( i < nNonLocalNodes ? i : nNonLocalNodes ) + j );
      for ( int j = 0; j < nNonlocalVariables; j++ )
        for ( int i = 0; i < nNonLocalNodes; i++ )
          pattern.push_back( i * ( nDim + nNonlocalVariables ) + nDim + j );
      return pattern;
    }();
    return permutationPattern;
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    assignNodeCoordinates( const double* coordinates )
  {
    localGeometryElement.assignNodeCoordinates( coordinates );
    nonLocalGeometryElement.assignNodeCoordinates( coordinates );
    // This assumes that the corner nodes (vertices) are listed before the mid-edge nodes!
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    initializeYourself()
  {
    const bool axisymmetric = sectionType == SectionType::Axisymmetric;

    if constexpr ( nDim == 2 )
      if ( axisymmetric )
        Spatial2D::Axisymmetric::checkNodesAreInTheMeridianHalfPlane( Eigen::Map<
                                                                        const Eigen::Matrix< double, nDim, nNodes > >(
                                                                        localGeometryElement.coordinates.data() ),
                                                                      elLabel );

    for ( QuadraturePoint& qp : qps ) {
      const auto          dNdXi = localGeometryElement.dNdXi( qp.xi );
      const JacobianSized J     = localGeometryElement.Jacobian( dNdXi );
      const JacobianSized JInv  = J.inverse();
      qp.detJ                   = J.determinant();
      qp.N                      = localGeometryElement.N( qp.xi );
      qp.dNdX                   = localGeometryElement.dNdX( dNdXi, JInv );

      qp.smallestElementExtent = localGeometryElement.smallestElementExtentAt( qp.xi );
      qp.referenceWaveSpeed.reset();

      if constexpr ( !nonLocalSharesShapeFunctions ) {
        const auto           dNdXi_K = nonLocalGeometryElement.dNdXi( qp.xi );
        const JacobianSizedK J_K     = nonLocalGeometryElement.Jacobian( dNdXi_K );
        const JacobianSizedK JInv_K  = J_K.inverse();
        qp.NK                        = nonLocalGeometryElement.N( qp.xi );
        qp.dNdXK                     = nonLocalGeometryElement.dNdX( dNdXi_K, JInv_K );
      }

      if ( axisymmetric )
        Spatial2D::Axisymmetric::checkRadiusOfQuadraturePoint( radiusAt( qp.xi ), elLabel );

      qp.J0xW = qp.weight * qp.detJ * sectionFactorAt( qp.xi );
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  double GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    sectionFactorAt( const XiSized& xi ) const
  {
    if constexpr ( nDim == 3 )
      return 1.0;
    else if constexpr ( nDim == 2 ) {
      if ( sectionType == SectionType::Axisymmetric )
        return 2.0 * Marmot::Math::Constants::Pi * radiusAt( xi );
      return elementProperties[0]; // thickness
    }
    else {
      if ( elementProperties.size() < 1 || !( elementProperties[0] > 0.0 ) )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": element " << elLabel
                                     << ": a one-dimensional element needs a positive cross section as its first "
                                        "element property." );
      return elementProperties[0]; // cross section
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  double GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::radiusAt(
    const XiSized& xi ) const
  {
    return ( localGeometryElement.NB( localGeometryElement.N( xi ) ) * localGeometryElement.coordinates )( 0 );
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  typename GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    BSizedAxisymmetric
    GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::axisymmetricB(
      const QuadraturePoint& qp ) const
  {
    return Spatial2D::Axisymmetric::BFromPlanarB< nNodes >( localGeometryElement.B( qp.dNdX ),
                                                            qp.N,
                                                            radiusAt( qp.xi ) );
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    computeKernels( const double* QTotal, const double* dQ, double* Pe, double* Ke, double time, double dT )
  {
    integrateInternalForce( QTotal, dQ, Pe, Ke, time, dT );
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    computeKernelsExplicit( const double* QTotal, const double* dQ, double* Pe, double time, double dT )
  {
    integrateInternalForce( QTotal, dQ, Pe, nullptr, time, dT );
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    integrateInternalForce( const double* QTotal, const double* dQ, double* Pe, double* Ke, double time, double dT )
  {
    bool sectionSupported = false;
    if constexpr ( nDim == 1 )
      sectionSupported = sectionType == SectionType::UniaxialStress;
    else if constexpr ( nDim == 2 )
      sectionSupported = sectionType == SectionType::PlaneStress || sectionType == SectionType::PlaneStrain ||
                         sectionType == SectionType::Axisymmetric;
    else if constexpr ( nDim == 3 )
      sectionSupported = sectionType == SectionType::Solid;

    if ( !sectionSupported )
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": element " << elLabel
                                   << ": invalid section type; 1D elements are uniaxial stress, 2D elements are plane "
                                      "stress, plane strain or axisymmetric, 3D elements are solid." );

    // energy gradients, if assigned, in the implicit update only
    const bool energyGradients = Ke != nullptr && dElasticEnergy_dQOutput != nullptr;
    if ( energyGradients ) {
      Eigen::Map< RhsSized >( dElasticEnergy_dQOutput ).setZero();
      Eigen::Map< RhsSized >( dDissipation_dQOutput ).setZero();
    }

    for ( QuadraturePoint& qp : qps ) {
      if constexpr ( nDim == 2 )
        if ( sectionType == SectionType::Axisymmetric ) {
          const BSizedAxisymmetric B = axisymmetricB( qp );
          integrateQuadraturePoint< ContinuumMechanics::Voigt::Axial >( qp,
                                                                        &B,
                                                                        QTotal,
                                                                        dQ,
                                                                        Pe,
                                                                        Ke,
                                                                        energyGradients,
                                                                        time,
                                                                        dT );
          continue;
        }

      /* B is not stored (see QuadraturePoint): the uniaxial, plane and solid sections evaluate the strain and the
       * internal force from dNdX, and form B for the tangent blocks only. */
      std::optional< BSized > B;
      if ( Ke )
        B = localGeometryElement.B( qp.dNdX );
      integrateQuadraturePoint< ParentGeometryElement::voigtSize >( qp,
                                                                    B ? &*B : nullptr,
                                                                    QTotal,
                                                                    dQ,
                                                                    Pe,
                                                                    Ke,
                                                                    energyGradients,
                                                                    time,
                                                                    dT );
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  template < ContinuumMechanics::Voigt::VoigtSize nComponents >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    integrateQuadraturePoint( QuadraturePoint&                                      qp,
                              const Eigen::Matrix< double, nComponents, sizeDoFU >* B,
                              const double*                                         QTotal_,
                              const double*                                         dQ_,
                              double*                                               Pe_,
                              double*                                               Ke_,
                              bool                                                  energyGradients,
                              double                                                time,
                              double                                                dT )
  {
    using namespace ContinuumMechanics::Voigt;
    using SectionVector = Eigen::Matrix< double, nComponents, 1 >;
    using SectionMatrix = Eigen::Matrix< double, nComponents, nComponents >;
    using increment = typename Marmot::Materials::MaterialGradientEnhancedHypoElastic< nNonlocalVariables >::increment;

    constexpr bool axisymmetric = nComponents == Axial;

    const Eigen::Map< const RhsSized >     QTotal( QTotal_ );
    const Eigen::Map< const RhsSized >     dQ( dQ_ );
    Eigen::Map< RhsSized >                 Pe( Pe_ );
    const Eigen::Ref< const USizedVector > dQU( dQ.head( sizeDoFU ) );
    const Eigen::Ref< const KSizedVector > dQK( dQ.tail( sizeDoFK ) );
    const Eigen::Ref< const KSizedVector > qK( QTotal.tail( sizeDoFK ) );
    Eigen::Ref< USizedVector >             fU( Pe.head( sizeDoFU ) );
    Eigen::Ref< KSizedVector >             fK( Pe.tail( sizeDoFK ) );

    const NSizedK&     N_K    = qp.N_K();
    const dNdXiSizedK& dNdX_K = qp.dNdX_K();

    // 1. strain increment of the section: the axisymmetric one through its operator, which carries the hoop row
    SectionVector dE;
    if constexpr ( axisymmetric )
      dE = *B * dQU;
    else
      dE = Discretizations::Elements::SmallStrain::strainIncrement< nDim, nNodes >( dQU, qp.dNdX );

    // 2. the non-local fields and their increments at the quadrature point
    NonlocalValues K;
    NonlocalValues dK;
    for ( int n = 0; n < nNonlocalVariables; n++ ) {
      const Eigen::Index idx = static_cast< Eigen::Index >( n ) * nNonLocalNodes;
      K( n )                 = N_K * qK.segment( idx, nNonLocalNodes );
      dK( n )                = N_K * dQK.segment( idx, nNonLocalNodes );
    }

    // 3. material update, through the 3D interface; plane stress and uniaxial stress iterate the free strains
    MaterialResponse res;
    res.stress               = qp.managedStateVars->stress;
    res.elasticEnergyDensity = qp.managedStateVars->elasticStrainEnergy / qp.J0xW;
    res.dissipation          = qp.managedStateVars->dissipation / qp.J0xW;
    res.stateVars            = qp.managedStateVars->materialStateVars.data();
    const increment inc      = { make3DVoigt< nComponents >( dE ), K, dK, time, dT };

    MaterialTangents                               tan;
    typename EnergyTangentProvider::energyTangents energyTan;

    bool planeStress    = false;
    bool uniaxialStress = false;
    if constexpr ( nComponents == TwoD )
      planeStress = sectionType == SectionType::PlaneStress;
    else if constexpr ( nComponents == OneD )
      uniaxialStress = sectionType == SectionType::UniaxialStress;

    if ( !Ke_ ) {
      if ( planeStress )
        qp.material->computePlaneStressExplicit( res, inc );
      else if ( uniaxialStress )
        qp.material->computeUniaxialStressExplicit( res, inc );
      else
        qp.material->computeStressExplicit( res, inc );
    }
    else if ( planeStress ) {
      if ( energyGradients )
        qp.energyTangentProvider->computePlaneStressWithEnergyTangents( res, tan, inc, energyTan );
      else
        qp.material->computePlaneStress( res, tan, inc );
      condenseFreeStrains( tan,
                           energyTan,
                           energyGradients,
                           ContinuumMechanics::ReducedStress::planeStressPrescribed,
                           ContinuumMechanics::ReducedStress::planeStressFree );
    }
    else if ( uniaxialStress ) {
      if ( energyGradients )
        qp.energyTangentProvider->computeUniaxialStressWithEnergyTangents( res, tan, inc, energyTan );
      else
        qp.material->computeUniaxialStress( res, tan, inc );
      condenseFreeStrains( tan,
                           energyTan,
                           energyGradients,
                           ContinuumMechanics::ReducedStress::uniaxialStressPrescribed,
                           ContinuumMechanics::ReducedStress::uniaxialStressFree );
    }
    else {
      if ( energyGradients )
        qp.energyTangentProvider->computeStressWithEnergyTangents( res, tan, inc, energyTan );
      else
        qp.material->computeStress( res, tan, inc );
    }

    /* 4. internal forces. The artificial bulk viscosity is added to the stress that is INTEGRATED, never to the one
     * that is STORED: the constitutive law must not see it and it must leave no trace in the state. With inactive
     * coefficients it is never evaluated, so a run that does not ask for it is bit-identical to one built before it
     * existed. In plane stress and uniaxial stress the free strains are not in the element's kinematics, so the trace
     * is over the prescribed normal components only and the term is approximate there; in plane strain, axisymmetric
     * and solid it is the volumetric strain increment.
     */
    SectionVector S = reduce3DVoigt< nComponents >( res.stress );

    if ( !Ke_ && bulkViscosityCoefficients.areActive() ) {
      // normal components: 11 (uniaxial); 11, 22 (plane); rr, zz, tt (axisymmetric); 11, 22, 33 (solid)
      constexpr int nNormalComponents = nComponents == OneD ? 1 : ( nComponents == TwoD ? 2 : 3 );
      S.template head< nNormalComponents >()
        .array() += bulkViscousStress( qp, res, K, dE.template head< nNormalComponents >().sum(), dT );
    }

    if constexpr ( axisymmetric )
      fU += B->transpose() * S * qp.J0xW;
    else
      Discretizations::Elements::SmallStrain::addInternalForce< nDim, nNodes >( fU, qp.dNdX, S, qp.J0xW );

    for ( int n = 0; n < nNonlocalVariables; n++ )
      addNonLocalResidualAt( fK.segment( n * nNonLocalNodes, nNonLocalNodes ), qp, n, K( n ), res, qK );

    // 5. tangent blocks and energy gradients, implicit only
    if ( Ke_ ) {
      Eigen::Map< KeSizedMatrix >                               Ke( Ke_ );
      Eigen::Ref< Eigen::Matrix< double, sizeDoFU, sizeDoFU > > kUU( Ke.topLeftCorner( sizeDoFU, sizeDoFU ) );
      Eigen::Ref< Eigen::Matrix< double, sizeDoFU, sizeDoFK > > kUK( Ke.topRightCorner( sizeDoFU, sizeDoFK ) );
      Eigen::Ref< Eigen::Matrix< double, sizeDoFK, sizeDoFU > > kKU( Ke.bottomLeftCorner( sizeDoFK, sizeDoFU ) );
      Eigen::Ref< Eigen::Matrix< double, sizeDoFK, sizeDoFK > > kKK( Ke.bottomRightCorner( sizeDoFK, sizeDoFK ) );

      const SectionMatrix C = sectionTangent< nComponents >( tan.dStressddStrain );
      kUU += B->transpose() * C * *B * qp.J0xW;

      for ( int n = 0; n < nNonlocalVariables; n++ ) {
        const Eigen::Index  idx        = static_cast< Eigen::Index >( n ) * nNonLocalNodes;
        const SectionVector dS_dK      = reduce3DVoigt< nComponents >( tan.dStressddK.col( n ) );
        const SectionVector dKLocal_dE = reduce3DVoigt< nComponents >( tan.dKLocalddStrain.row( n ).transpose() );

        kUK.block( 0, idx, sizeDoFU, nNonLocalNodes ) += B->transpose() * dS_dK * N_K * qp.J0xW;
        kKU.block( idx, 0, nNonLocalNodes, sizeDoFU ) += N_K.transpose() * -dKLocal_dE.transpose() * *B * qp.J0xW;
        kKK.block( idx,
                   idx,
                   nNonLocalNodes,
                   nNonLocalNodes ) += ( N_K.transpose() * N_K + res.c( n ) * dNdX_K.transpose() * dNdX_K +
                                         dNdX_K.transpose() *
                                           ( tan.dcddK( n ) * nonLocalFieldGradientAt( qp, n, qK ) ) * N_K -
                                         N_K.transpose() * tan.dKLocalddK( n, n ) * N_K ) *
                                       qp.J0xW;
      }

      if ( energyGradients ) {
        Eigen::Map< RhsSized > dElasticEnergy_dQ( dElasticEnergy_dQOutput );
        Eigen::Map< RhsSized > dDissipation_dQ( dDissipation_dQOutput );

        dElasticEnergy_dQ.head( sizeDoFU ) += B->transpose() *
                                              reduce3DVoigt< nComponents >( energyTan.dElasticEnergyDensity_dStrain ) *
                                              qp.J0xW;
        dDissipation_dQ.head( sizeDoFU ) += B->transpose() *
                                            reduce3DVoigt< nComponents >( energyTan.dDissipation_dStrain ) * qp.J0xW;
        for ( int n = 0; n < nNonlocalVariables; n++ ) {
          const Eigen::Index idx = sizeDoFU + static_cast< Eigen::Index >( n ) * nNonLocalNodes;
          dElasticEnergy_dQ.segment( idx, nNonLocalNodes ) += N_K.transpose() *
                                                              energyTan.dElasticEnergyDensity_dK( n ) * qp.J0xW;
          dDissipation_dQ.segment( idx, nNonLocalNodes ) += N_K.transpose() * energyTan.dDissipation_dK( n ) * qp.J0xW;
        }
      }
    }

    // 6. the updated state
    qp.managedStateVars->stress              = res.stress;
    qp.managedStateVars->elasticStrainEnergy = res.elasticEnergyDensity * qp.J0xW;
    qp.managedStateVars->dissipation         = res.dissipation * qp.J0xW;
    qp.managedStateVars->totalStrainEnergy   = ( res.elasticEnergyDensity + res.dissipation ) * qp.J0xW;
    qp.managedStateVars->strain += make3DVoigt< nComponents >( dE );
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  template < std::size_t nP_, std::size_t nF_ >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    condenseFreeStrains( MaterialTangents&                               tan,
                         typename EnergyTangentProvider::energyTangents& energyTan,
                         bool                                            energyGradients,
                         const std::array< int, nP_ >&                   p,
                         const std::array< int, nF_ >&                   f )
  {
    using namespace ContinuumMechanics::ReducedStress;
    using MatrixNonlocal6 = Eigen::Matrix< double, 6, nNonlocalVariables >;
    constexpr int nP      = static_cast< int >( nP_ );
    constexpr int nF      = static_cast< int >( nF_ );

    const auto condensation = condense( tan.dStressddStrain, p, f );

    Eigen::Matrix< double, nF, nNonlocalVariables > dStressF_dK;
    for ( int j = 0; j < nF; j++ )
      dStressF_dK.row( j ) = tan.dStressddK.row( f[j] );
    const Eigen::Matrix< double, nF, nNonlocalVariables > dStrainF_dK = freeStrainSensitivity( condensation,
                                                                                               dStressF_dK );

    // the 3D strain wrt the prescribed strain and wrt the nonlocal variables
    Eigen::Matrix< double, 6, nP > dStrain_dStrainP = Eigen::Matrix< double, 6, nP >::Zero();
    MatrixNonlocal6                dStrain_dK       = MatrixNonlocal6::Zero();
    for ( int j = 0; j < nP; j++ )
      dStrain_dStrainP( p[j], j ) = 1.;
    for ( int j = 0; j < nF; j++ ) {
      dStrain_dStrainP.row( f[j] ) = condensation.dStrainF_dStrainP.row( j );
      dStrain_dK.row( f[j] )       = dStrainF_dK.row( j );
    }

    // the derivatives wrt the nonlocal variables include the free strains
    tan.dStressddK += tan.dStressddStrain * dStrain_dK;
    tan.dKLocalddK += tan.dKLocalddStrain * dStrain_dK;

    // the derivatives wrt the strain become those wrt the prescribed strain, stored at the prescribed components
    const Eigen::Matrix< double, nNonlocalVariables, nP > dKLocal_dStrainP = tan.dKLocalddStrain * dStrain_dStrainP;
    tan.dKLocalddStrain.setZero();
    tan.dStressddStrain.setZero();
    for ( int j = 0; j < nP; j++ ) {
      tan.dKLocalddStrain.col( p[j] ) = dKLocal_dStrainP.col( j );
      for ( int i = 0; i < nP; i++ )
        tan.dStressddStrain( p[i], p[j] ) = condensation.dStressP_dStrainP( i, j );
    }

    // total derivatives of the energy densities wrt the prescribed strain and the nonlocal variables
    if ( energyGradients ) {
      energyTan.dElasticEnergyDensity_dK += dStrain_dK.transpose() * energyTan.dElasticEnergyDensity_dStrain;
      energyTan.dDissipation_dK += dStrain_dK.transpose() * energyTan.dDissipation_dStrain;

      const Eigen::Matrix< double, nP, 1 > dElasticEnergyDensity_dStrainP = dStrain_dStrainP.transpose() *
                                                                            energyTan.dElasticEnergyDensity_dStrain;
      const Eigen::Matrix< double, nP, 1 > dDissipation_dStrainP = dStrain_dStrainP.transpose() *
                                                                   energyTan.dDissipation_dStrain;
      energyTan.dElasticEnergyDensity_dStrain.setZero();
      energyTan.dDissipation_dStrain.setZero();
      for ( int j = 0; j < nP; j++ ) {
        energyTan.dElasticEnergyDensity_dStrain( p[j] ) = dElasticEnergyDensity_dStrainP( j );
        energyTan.dDissipation_dStrain( p[j] )          = dDissipation_dStrainP( j );
      }
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  template < ContinuumMechanics::Voigt::VoigtSize nComponents >
  Eigen::Matrix< double, nComponents, nComponents > GeneralGradientEnhancedDisplacementFiniteElement<
    nDim,
    nNodes,
    nNonlocalVariables,
    nNonLocalNodes >::sectionTangent( const Marmot::Math::Matrix6d& C )
  {
    // eps_33 = 0 (plane strain) and gamma_rt = gamma_zt = 0 (axisymmetric) are kinematic, so the block is exact; in
    // plane stress and uniaxial stress, C carries the condensed tangent at the prescribed components
    if constexpr ( nComponents == ContinuumMechanics::Voigt::OneD )
      return C.template topLeftCorner< 1, 1 >();
    else if constexpr ( nComponents == ContinuumMechanics::Voigt::TwoD )
      return ContinuumMechanics::PlaneStrain::getPlaneStrainTangent( C );
    else if constexpr ( nComponents == ContinuumMechanics::Voigt::Axial )
      return Spatial2D::Axisymmetric::sectionTangent( C );
    else
      return C;
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  double GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    bulkViscousStress( QuadraturePoint&        qp,
                       const MaterialResponse& res,
                       const NonlocalValues&   K,
                       double                  volumetricStrainIncrement,
                       double                  dT )
  {
    /* The reference is the speed at a ZERO non-local field -- what the default argument asks
     * for -- not "the speed the first time this was called". The two queries then differ in
     * the field alone, so their ratio measures damage and nothing else, on a restart and after
     * a refinement alike.
     */
    if ( !qp.referenceWaveSpeed )
      qp.referenceWaveSpeed = qp.material->getMaximumWaveSpeed( res );
    const double referenceWaveSpeed = *qp.referenceWaveSpeed;

    /* Evaluated here rather than inside the viscous stress because it is the only part that
     * needs the CURRENT tangent -- a full constitutive evaluation per quadrature point per
     * increment unless the material has a closed form for it, which is the material's
     * business and not the element's. At the default exponent the material is
     * never asked, so such a deck integrates exactly what it did before. The current field
     * must be passed explicitly: it is an INPUT to the constitutive
     * law, so a query without it asks for the response at a field of zero -- the undamaged
     * tangent, wherever damage is driven by that field alone. Omitting it made this factor
     * identically 1.0 and the property inert.
     */
    const double degradation = bulkViscosityCoefficients.isDegraded()
                                 ? Discretizations::Elements::BulkViscosity::
                                     degradationFactor( qp.material->getMaximumWaveSpeed( res, K ),
                                                        referenceWaveSpeed,
                                                        bulkViscosityCoefficients.degradation )
                                 : 1.0;

    return degradation *
           Discretizations::Elements::BulkViscosity::viscousStressFromIncrement( volumetricStrainIncrement,
                                                                                 dT,
                                                                                 qp.material->getDensity(
                                                                                   qp.managedStateVars
                                                                                     ->materialStateVars.data() ),
                                                                                 referenceWaveSpeed,
                                                                                 qp.smallestElementExtent,
                                                                                 bulkViscosityCoefficients );
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    computeConsistentInertia( double* M )
  {
    Eigen::Map< KeSizedMatrix > Me( M );
    Me.setZero();

    /* The non-local block carries what the LUMPED path assembles there: the micro-inertia. It
     * used to carry the viscosity, from before inertia and damping were told apart, which left an
     * implicit consumer integrating the field with a viscosity as its mass. Zero where the material
     * provides none is correct -- the field is then first order and has no inertia. There is no
     * consistent counterpart to computeLumpedDamping() yet.
     */

    for ( const auto& point :
          Discretizations::Elements::ConsistentMass::integrationRule( localGeometryElement.shape ) ) {
      const XiSized xi = point.xi;
      const auto&   qp = qps[Discretizations::Elements::ConsistentMass::nearestQuadraturePoint( point.xi, qps )];
      // at the point of the mass rule, not at the nearest quadrature point: 2 pi r varies over the element
      const double sectionFactor = sectionFactorAt( xi );
      const double J0xW          = point.weight *
                          localGeometryElement.Jacobian( localGeometryElement.dNdXi( xi ) ).determinant() *
                          sectionFactor;
      const auto    N_  = localGeometryElement.NB( localGeometryElement.N( xi ) );
      const NSizedK N_K = nonLocalGeometryElement.N( xi );
      const double  rho = qp.material->getDensity( qp.managedStateVars->materialStateVars.data() );
      Me.topLeftCorner( sizeDoFU, sizeDoFU ) += N_.transpose() * N_ * J0xW * rho;

      const std::vector< double > m_k = qp.material->getNonlocalMicroInertia(
        qp.managedStateVars->materialStateVars.data() );
      for ( int n = 0; n < nNonlocalVariables; n++ ) {
        Eigen::Index idx = n * nNonLocalNodes;
        Me.template bottomRightCorner< sizeDoFK, sizeDoFK >()
          .template block< nNonLocalNodes, nNonLocalNodes >( idx, idx ) += N_K.transpose() * N_K * J0xW * m_k[n];
      }
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    computeLumpedInertia( double* M )
  {
    Eigen::Map< RhsSized > LMM( M );
    LMM.setZero();

    /* Row sums of the consistent mass matrix, from this element's own shape functions and from the
     * linear (corner-node) shape functions of the same element. Density-free: the blend weight and
     * the mass distribution are properties of the element geometry alone, and deriving them in one
     * place is what keeps this function and computeCriticalTimeStepForExplicitDynamics consistent
     * with each other -- a time step derived from a different mass distribution than the one
     * actually assembled is exactly the kind of inconsistency that surfaces as an unexplained
     * instability rather than as a clean failure.
     */
    constexpr int nNodesLinear = Marmot::Discretizations::Elements::MassLumping::nLinearNodes< nDim, nNodes >();

    // computeLumpedInertia() only knows how to weight the non-local block against either the
    // displacement interpolation itself (equal-order, nNonLocalNodes == nNodes) or the linear
    // corner-node interpolation (reduced-order, nNonLocalNodes == nNodesLinear); assigning N_lin
    // to a differently-sized non-local weight vector below would silently misbehave for any other
    // nNonLocalNodes.
    static_assert( nNodes == nNonLocalNodes || nNonLocalNodes == nNodesLinear,
                   "GeneralGradientEnhancedDisplacementFiniteElement::computeLumpedInertia requires the "
                   "non-local field to use either the displacement interpolation order (nNonLocalNodes == "
                   "nNodes) or linear corner-node interpolation (nNonLocalNodes == the number of corner nodes)." );

    auto            linGeometryEl    = Marmot::Discretizations::Elements::GeometryElement< nDim, nNodesLinear >();
    Eigen::VectorXd rowSumsHighOrder = Eigen::VectorXd::Zero( nNodes );
    Eigen::VectorXd rowSumsLinear    = Eigen::VectorXd::Zero( nNodesLinear );
    for ( const auto& qp : qps ) {
      rowSumsHighOrder += Eigen::VectorXd( localGeometryElement.N( qp.xi ) ) * qp.J0xW;
      rowSumsLinear += Eigen::VectorXd( linGeometryEl.N( qp.xi ) ) * qp.J0xW;
    }
    const double weight = Discretizations::Elements::MassLumping::manifoldBlendWeight( rowSumsHighOrder,
                                                                                       rowSumsLinear );

    for ( const auto& qp : qps ) {
      const auto N_    = localGeometryElement.N( qp.xi );
      const auto N_lin = linGeometryEl.N( qp.xi );

      Eigen::VectorXd N_weighted = weight * ( N_ );
      N_weighted.template head< nNodesLinear >() += ( 1.0 - weight ) * N_lin;

      // when nNodes == nNonlocalNodes
      Eigen::VectorXd N_weighted_nonlocal;
      if constexpr ( nNodes != nNonLocalNodes ) {
        N_weighted_nonlocal = Eigen::VectorXd::Zero( nNonLocalNodes );
        N_weighted_nonlocal = N_lin;
      }
      else {
        N_weighted_nonlocal = N_weighted;
      }

      const double    rho = qp.material->getDensity( qp.managedStateVars->materialStateVars.data() );
      Eigen::VectorXd m_  = N_weighted * qp.J0xW * rho;
      for ( int i = 0; i < nNodes; i++ ) {
        for ( int d = 0; d < nDim; d++ )
          LMM( i * nDim + d ) += m_( i );
      }

      const std::vector< double > m_k = qp.material->getNonlocalMicroInertia(
        qp.managedStateVars->materialStateVars.data() );
      for ( int n = 0; n < nNonlocalVariables; n++ ) {
        Eigen::Index    idx = n * nNonLocalNodes;
        Eigen::VectorXd mK  = N_weighted_nonlocal * qp.J0xW * m_k[n];
        for ( int i = 0; i < nNonLocalNodes; i++ )
          LMM( sizeDoFU + idx + i ) += mK( i );
      }
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    computeLumpedDamping( double* C )
  {
    Eigen::Map< RhsSized > LMM( C );
    LMM.setZero();

    // The displacement block carries no damping through this path -- only the non-local block,
    // via the material's non-local viscosity, is assembled below.

    /* The blend below is deliberately the same one computeLumpedInertia() applies to the non-local
     * block, and is now the same in every respect: since the micro-inertia became a material
     * property both coefficients are material responses read per quadrature point, so the two
     * blocks differ only in which of the two they multiply. The blend is still derived here rather
     * than shared through a helper, because the critical time step is read off the RATIO of the two
     * distributions and a helper that drifted would be invisible in either one alone -- but there
     * is no longer anything preventing that helper from existing.
     */
    constexpr int nNodesLinear = Marmot::Discretizations::Elements::MassLumping::nLinearNodes< nDim, nNodes >();

    // The same precondition computeLumpedInertia() carries, and for the same reason: below,
    // N_weighted_nonlocal is assigned the LINEAR shape function vector and then indexed as though
    // it held nNonLocalNodes entries, which reads past its end for any other non-local
    // interpolation order.
    static_assert( nNodes == nNonLocalNodes || nNonLocalNodes == nNodesLinear,
                   "GeneralGradientEnhancedDisplacementFiniteElement::computeLumpedDamping requires the "
                   "non-local field to use either the displacement interpolation order (nNonLocalNodes == "
                   "nNodes) or linear corner-node interpolation (nNonLocalNodes == the number of corner nodes)." );

    auto            linGeometryEl    = Marmot::Discretizations::Elements::GeometryElement< nDim, nNodesLinear >();
    Eigen::VectorXd rowSumsHighOrder = Eigen::VectorXd::Zero( nNodes );
    Eigen::VectorXd rowSumsLinear    = Eigen::VectorXd::Zero( nNodesLinear );
    for ( const auto& qp : qps ) {
      rowSumsHighOrder += Eigen::VectorXd( localGeometryElement.N( qp.xi ) ) * qp.J0xW;
      rowSumsLinear += Eigen::VectorXd( linGeometryEl.N( qp.xi ) ) * qp.J0xW;
    }
    const double weight = Discretizations::Elements::MassLumping::manifoldBlendWeight( rowSumsHighOrder,
                                                                                       rowSumsLinear );

    for ( const auto& qp : qps ) {
      const auto N_    = localGeometryElement.N( qp.xi );
      const auto N_lin = linGeometryEl.N( qp.xi );

      Eigen::VectorXd N_weighted = weight * ( N_ );
      N_weighted.template head< nNodesLinear >() += ( 1.0 - weight ) * N_lin;

      Eigen::VectorXd N_weighted_nonlocal;
      if constexpr ( nNodes != nNonLocalNodes )
        N_weighted_nonlocal = N_lin;
      else
        N_weighted_nonlocal = N_weighted;

      const std::vector< double > eta = qp.material->getNonlocalViscosity(
        qp.managedStateVars->materialStateVars.data() );
      for ( int n = 0; n < nNonlocalVariables; n++ ) {
        Eigen::Index    idx = n * nNonLocalNodes;
        Eigen::VectorXd cK  = N_weighted_nonlocal * qp.J0xW * eta[n];
        for ( int i = 0; i < nNonLocalNodes; i++ )
          LMM( sizeDoFU + idx + i ) += cK( i );
      }
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    computeCriticalTimeStepForExplicitDynamics( double& criticalTimeStep, const double* QTotal )
  {
    using response  = typename Marmot::Materials::MaterialGradientEnhancedHypoElastic< nNonlocalVariables >::response;
    using increment = typename Marmot::Materials::MaterialGradientEnhancedHypoElastic< nNonlocalVariables >::increment;

    /* The displacement field's limit: the element's own eigenvalue bound, from the strain operator it integrates its
     * internal force with and the displacement block of the lumped mass it assembles; see
     * Marmot::Discretizations::Elements::CriticalTimeStep. The non-local field is handled separately below, and only
     * where it has been made second order in time: a first-order non-local field has a forward-Euler limit set by its
     * viscosity against the Helmholtz operator, which is a different formula, is not a wave speed, and is still not
     * checked anywhere. */
    Discretizations::Elements::CriticalTimeStep::IsotropicElasticStiffnessBound stiffnessBound( sizeDoFU );
    double                                                                      pWaveModulus = 0.0;
    for ( int i = 0; i < static_cast< int >( qps.size() ); i++ ) {
      const auto& qp = qps[i];
      if constexpr ( nDim == 2 ) {
        if ( sectionType == SectionType::Axisymmetric )
          stiffnessBound.addQuadraturePoint( axisymmetricB( qp ), 3, qp.J0xW );
        else
          stiffnessBound.addQuadraturePoint( localGeometryElement.B( qp.dNdX ), nDim, qp.J0xW );
      }
      else
        stiffnessBound.addQuadraturePoint( localGeometryElement.B( qp.dNdX ), nDim, qp.J0xW );

      response waveSpeedResponse;
      waveSpeedResponse.stress = qp.managedStateVars->stress;
      waveSpeedResponse.KLocal.setZero();
      waveSpeedResponse.c.setZero();
      waveSpeedResponse.stateVars            = qp.managedStateVars->materialStateVars.data();
      waveSpeedResponse.elasticEnergyDensity = qp.managedStateVars->elasticStrainEnergy / qp.J0xW;
      waveSpeedResponse.dissipation          = qp.managedStateVars->dissipation / qp.J0xW;

      const double c   = qp.material->getMaximumWaveSpeed( waveSpeedResponse );
      const double rho = qp.material->getDensity( qp.managedStateVars->materialStateVars.data() );
      pWaveModulus = std::max( pWaveModulus, CriticalTimeStep::pWaveModulusOfQuadraturePoint( rho, c, elLabel, i ) );
    }

    /* The inertia that is actually ASSEMBLED, read by calling the very function that assembles it rather than
     * re-deriving the lumping here; the non-local part below reads its block as well. */
    RhsSized lumpedInertia = RhsSized::Zero();
    computeLumpedInertia( lumpedInertia.data() );
    criticalTimeStep = stiffnessBound.criticalTimeStep( lumpedInertia.head( sizeDoFU ), pWaveModulus );

    /* The non-local field's own limit, where it has one. Without a micro-inertia that field is
     * first order in time and is not integrated by the central-difference update this function's
     * estimate belongs to, so there is nothing here to bound.
     *
     * Asked of the material, quadrature point by quadrature point, since that is where the
     * micro-inertia lives -- and asked before the lumped damping is assembled below, so that the
     * parabolic case, which is every deck that has not opted in, does not pay for it.
     */
    bool anyMicroInertia = false;
    for ( const auto& qp : qps ) {
      const std::vector< double > m_k = qp.material->getNonlocalMicroInertia(
        qp.managedStateVars->materialStateVars.data() );
      anyMicroInertia = anyMicroInertia || std::any_of( m_k.begin(), m_k.end(), []( double m ) { return m > 0.0; } );
    }
    if ( !anyMicroInertia )
      return;

    /* Kept so that the caller can be told WHICH of the two limits it is being given. The
     * distinction decides whether anything the user might reach for actually raises the increment:
     * the mechanical limit answers to mass scaling and to the mesh, the non-local one to the
     * micro-inertia and hence to the non-local viscosity, and neither responds to the other's knob.
     */
    const double mechanicalTimeStep = criticalTimeStep;

    /* The damping that is actually ASSEMBLED, read like the inertia above. The non-local blocks of
     * the two are m_k * r_i and eta * r_i with the same weights r_i, so the ratio below is the
     * field's damping rate whatever the lumping does.
     */
    RhsSized lumpedDamping = RhsSized::Zero();
    computeLumpedDamping( lumpedDamping.data() );

    Eigen::Map< const RhsSized >           Q( QTotal );
    const Eigen::Ref< const KSizedVector > qK( Q.tail( sizeDoFK ) );

    /* The interaction parameters c are a material RESPONSE, not a stored property, so a stress
     * evaluation is the only way to read them. Done on a SCRATCH copy of the state variables with
     * a zero strain increment, so it leaves no trace, and once per element per step rather than
     * per increment. c does not depend on the section assumption, so that is not dispatched on.
     */
    Eigen::MatrixXd cAtQp( nNonlocalVariables, static_cast< Eigen::Index >( qps.size() ) );

    for ( size_t i = 0; i < qps.size(); i++ ) {
      const QuadraturePoint& qp = qps[i];

      Eigen::VectorXd scratchStateVars = qp.managedStateVars->materialStateVars;

      Eigen::Vector< double, nNonlocalVariables > K;
      for ( int n = 0; n < nNonlocalVariables; n++ )
        K( n ) = qp.N_K() * qK.segment( n * nNonLocalNodes, nNonLocalNodes );

      response nonlocalResponse;
      nonlocalResponse.stress = qp.managedStateVars->stress;
      nonlocalResponse.KLocal.setZero();
      nonlocalResponse.c.setZero();
      nonlocalResponse.stateVars            = scratchStateVars.data();
      nonlocalResponse.elasticEnergyDensity = qp.managedStateVars->elasticStrainEnergy / qp.J0xW;
      nonlocalResponse.dissipation          = qp.managedStateVars->dissipation / qp.J0xW;

      const increment noIncrement = { Marmot::Math::Vector6d::Zero(),
                                      K,
                                      Eigen::Vector< double, nNonlocalVariables >::Zero(),
                                      0.0,
                                      0.0 };

      qp.material->computeStressExplicit( nonlocalResponse, noIncrement );

      cAtQp.col( static_cast< Eigen::Index >( i ) ) = nonlocalResponse.c;
    }

    for ( int n = 0; n < nNonlocalVariables; n++ ) {

      /* One non-local variable may carry a micro-inertia while another does not. The one that does
       * not is first order in time and has no limit to contribute here, and its lumped
       * micro-inertia is zero, which is exactly what would make the bound below divide by zero.
       * Read off the assembled block rather than off the material, because that is what the bound
       * divides by, and because the material may report the micro-inertia per quadrature point
       * while this block is one number per non-local node.
       */
      if ( !( lumpedInertia.segment( sizeDoFU + n * nNonLocalNodes, nNonLocalNodes ).array() > 0.0 ).any() )
        continue;

      Eigen::Matrix< double, nNonLocalNodes, nNonLocalNodes >
        KK = Eigen::Matrix< double, nNonLocalNodes, nNonLocalNodes >::Zero();

      for ( size_t i = 0; i < qps.size(); i++ ) {
        const QuadraturePoint& qp = qps[i];
        KK += ( qp.N_K().transpose() * qp.N_K() +
                cAtQp( n, static_cast< Eigen::Index >( i ) ) * qp.dNdX_K().transpose() * qp.dNdX_K() ) *
              qp.J0xW;
      }

      for ( int i = 0; i < nNonLocalNodes; i++ ) {
        const Eigen::Index idx = sizeDoFU + n * nNonLocalNodes + i;

        const double lumpedInertiaHere = lumpedInertia( idx );
        if ( lumpedInertiaHere <= 0.0 )
          continue;

        // Gershgorin: no eigenvalue of M^-1 K lies outside the union of the discs its rows define,
        // and the matrix is similar to a symmetric positive definite one, so this bounds the
        // largest.
        const double omegaMax = std::sqrt( KK.row( i ).cwiseAbs().sum() / lumpedInertiaHere );

        // The damping ratio of that highest mode. The non-local viscosity damps it proportionally
        // to the mass, so the ratio falls off as the frequency rises: it is the LOW modes this
        // damping controls, and the highest one is barely touched -- which is why the factor below
        // is close to one for any reasonable viscosity and is included for correctness rather than
        // for the increment it buys.
        const double zeta = 0.5 * ( lumpedDamping( idx ) / lumpedInertiaHere ) / omegaMax;

        const double dt = 2.0 / omegaMax * ( std::sqrt( 1.0 + zeta * zeta ) - zeta );

        if ( dt < criticalTimeStep )
          criticalTimeStep = dt;
      }
    }

    /* Say so when the non-local field, not the mesh, bounds the increment. The caller receives one
     * number and the two remedies are disjoint: a run bounded here gains nothing from mass scaling,
     * since no density enters this bound, and needs a larger micro-inertia -- and hence, once that
     * is at its non-ringing cap of eta^2/4, a larger non-local viscosity to raise the cap. Both
     * limits are linear in h once h << l, so whichever is in charge stays in charge under
     * refinement. Warned once per element type, since Marmot::Utilities::Journal has no verbosity levels.
     */
    /* Atomic because the critical time step may be evaluated per element in parallel: a plain bool
     * is a data race, and the exchange is what makes "once" once rather than once per thread. Being
     * a function-local static, "once" lasts as long as the PROCESS -- a second analysis in the same
     * process stays silent, which is the trade against one identical line per element.
     */
    static std::atomic< bool > nonlocalLimitAlreadyReported{ false };
    if ( criticalTimeStep < mechanicalTimeStep && !nonlocalLimitAlreadyReported.exchange( true ) ) {
      Marmot::Utilities::Journal::
        warningToMSG( Marmot::Utilities::MakeString()
                      << "element " << elLabel << ": the critical time step is bounded by the NON-LOCAL "
                      << "field (" << criticalTimeStep << " s), not by the mesh (" << mechanicalTimeStep
                      << " s). Mass scaling cannot raise it -- no density enters "
                      << "that bound. Raise the micro-inertia m_k, which is the mass of this bound. It "
                      << "is an element property in its own right, but it is capped at eta^2/4 by the "
                      << "requirement that the field not ring, so raising it beyond that cap means "
                      << "raising the material's non-local viscosity eta with it. Reported once per "
                      << "element type." );
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    computeInternalEnergy( double& internalEnergy )
  {
    internalEnergy = 0.0;
    for ( const auto& qp : qps ) {
      internalEnergy += qp.managedStateVars->totalStrainEnergy;
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    assignEnergyGradientOutput( double* dElasticEnergy_dQ, double* dDissipation_dQ )
  {
    if ( ( dElasticEnergy_dQ == nullptr ) != ( dDissipation_dQ == nullptr ) )
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": assign both energy gradient outputs, or none." );

    if ( dElasticEnergy_dQ )
      checkEnergyGradientSupport();

    dElasticEnergy_dQOutput = dElasticEnergy_dQ;
    dDissipation_dQOutput   = dDissipation_dQ;
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    checkEnergyGradientSupport() const
  {
    for ( const auto& qp : qps ) {
      if ( !qp.material )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": element " << elLabel
                                     << ": assign the material section before the energy gradient outputs." );
      if ( !qp.energyTangentProvider )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": element " << elLabel
                                     << ": the material provides no energy tangents "
                                        "(Marmot::Materials::GradientEnhancedHypoElasticEnergyTangentProvider)." );
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    computeDistributedLoad( Marmot::Discretizations::Elements::Element::DistributedLoadTypes loadType,
                            double*                                                          P,
                            [[maybe_unused]] double*                                         K,
                            int                                                              elementFace,
                            const double*                                                    load,
                            [[maybe_unused]] const double*                                   QTotal,
                            [[maybe_unused]] double                                          time,
                            [[maybe_unused]] double                                          dT )
  {

    Eigen::Map< RhsSized >     P_( P );
    Eigen::Ref< USizedVector > fU( P_.head( sizeDoFU ) );

    // the boundary element of an axisymmetric element integrates over the ring; plane elements multiply by thickness
    const bool axisymmetric = sectionType == SectionType::Axisymmetric;

    switch ( loadType ) {

    case Marmot::Discretizations::Elements::Element::Pressure: {
      const double p = load[0];

      Discretizations::Elements::BoundaryElement boundaryEl( localGeometryElement.shape,
                                                             elementFace,
                                                             nDim,
                                                             localGeometryElement.coordinates,
                                                             axisymmetric );

      Eigen::VectorXd Pk = -p * boundaryEl.computeSurfaceNormalVectorialLoadVector();

      if constexpr ( nDim == 2 )
        if ( !axisymmetric )
          Pk *= elementProperties[0]; // thickness

      boundaryEl.assembleIntoParentVectorial( Pk, fU );

      break;
    }
    default: {
      throw std::invalid_argument( "Invalid Load Type specified" );
    }
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    setInitialConditions( StateTypes state, const double* values )
  {
    switch ( state ) {
    case Marmot::Discretizations::Elements::Element::GeostaticStress: {
      // the vertical coordinate x_2 does not exist in a bar
      if constexpr ( nDim == 1 )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": element " << elLabel
                                     << ": a geostatic stress needs a 2D or 3D element." );
      else
        for ( QuadraturePoint& qp : qps ) {

          XiSized coordAtGauss = localGeometryElement.NB( localGeometryElement.N( qp.xi ) ) *
                                 localGeometryElement.coordinates;

          const double sigY1 = values[0];
          const double sigY2 = values[2];
          const double y1    = values[1];
          const double y2    = values[3];

          using namespace Math;
          qp.managedStateVars->stress( 1 ) = linearInterpolation( coordAtGauss[1], y1, y2, sigY1, sigY2 ); // sigma_y
          qp.managedStateVars->stress( 0 ) = values[4] * qp.managedStateVars->stress( 1 );                 // sigma_x
          qp.managedStateVars->stress( 2 ) = values[5] * qp.managedStateVars->stress( 1 );                 // sigma_z
        }
      break;
    }
    case Marmot::Discretizations::Elements::Element::MarmotMaterialStateVars: {
      throw std::invalid_argument( "Please use initializeStateVars directly on material" );
    }
    case Marmot::Discretizations::Elements::Element::MarmotMaterialInitialization: {
      for ( QuadraturePoint& qp : qps ) {
        qp.material->initializeYourself( qp.managedStateVars->materialStateVars.data(),
                                         static_cast< int >( qp.managedStateVars->materialStateVars.size() ) );
      }
      break;
    }
    default:
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": invalid initial condition" );
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    computeBodyForce( double*                  P_,
                      [[maybe_unused]] double* K,
                      const double*            load,

                      [[maybe_unused]] const double* QTotal,
                      [[maybe_unused]] double        time,
                      [[maybe_unused]] double        dT )
  {
    Eigen::Map< RhsSized >                                     P( P_ );
    Eigen::Ref< USizedVector >                                 Pe( P.head( sizeDoFU ) );
    const Eigen::Map< const Eigen::Matrix< double, nDim, 1 > > f( load );

    for ( const auto& qp : qps )
      Pe += localGeometryElement.NB( localGeometryElement.N( qp.xi ) ).transpose() * f * qp.J0xW;
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  std::vector< double > GeneralGradientEnhancedDisplacementFiniteElement< nDim,
                                                                          nNodes,
                                                                          nNonlocalVariables,
                                                                          nNonLocalNodes >::getCoordinatesAtCenter()
  {
    std::vector< double > coords( nDim );

    Eigen::Map< XiSized > coordsMap( &coords[0] );
    coordsMap = localGeometryElement.center();
    return coords;
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  std::vector< std::vector< double > > GeneralGradientEnhancedDisplacementFiniteElement<
    nDim,
    nNodes,
    nNonlocalVariables,
    nNonLocalNodes >::getCoordinatesAtQuadraturePoints()
  {
    std::vector< std::vector< double > > listedCoords;

    std::vector< double > coords( nDim );
    Eigen::Map< XiSized > coordsMap( &coords[0] );

    for ( const auto& qp : qps ) {
      coordsMap = localGeometryElement.NB( localGeometryElement.N( qp.xi ) ) * localGeometryElement.coordinates;
      listedCoords.push_back( coords );
    }

    return listedCoords;
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  int GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    getNumberOfQuadraturePoints()
  {
    return static_cast< int >( qps.size() );
  }
} // namespace Marmot::Discretizations::Elements
