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
   * @tparam nDim Number of spatial dimensions (2 or 3).
   * @tparam nNodes Number of element nodes for the displacement field.
   * @tparam nNonlocalVariables Number of nonlocal variables.
   * @tparam nNonLocalNodes Number of nonlocal element nodes. Usually the order of the nonlocal interpolation is similar
   * or one order lower than the local interpolation, so nNonLocalNodes <= nNodes.
   * @brief General Gradient Enhanced Displacement-based finite element template.
   * @details Uses linearized kinematics (small strains) and supports 2D (plane stress, plane strain and
   * axisymmetric) and 3D formulations via a section assumption. The constitutive updates at the quadrature points are
   * delegated to a Marmot material.
   *
   * Start reading in computeKernels(): a loop over the quadrature points with the discretized weak form and its
   * tangent. computeKernelsExplicit() is the same loop without tangents. Inertia, damping and the critical time step
   * are for dynamics.
   */
  template < int nDim, int nNodes, int nNonlocalVariables = 1, int nNonLocalNodes = nNodes >
  class GeneralGradientEnhancedDisplacementFiniteElement : public Element, public EnergyGradientProvider {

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
     */
    enum SectionType {
      PlaneStress,
      PlaneStrain,
      Solid,
      Axisymmetric,
    };

    static constexpr int nDofPerNodeU = nDim;
    static constexpr int nDofPerNodeK = nNonlocalVariables;

    static constexpr int sizeLoadVector = nNodes * nDofPerNodeU + nNonLocalNodes * nDofPerNodeK;
    static constexpr int nCoordinates   = nNodes * nDim;

    static constexpr int sizeDoFU = nNodes * nDofPerNodeU;
    static constexpr int sizeDoFK = nNonLocalNodes * nDofPerNodeK;

    GeometryElement< nDim, nNodes >         localGeometryElement;
    GeometryElement< nDim, nNonLocalNodes > nonLocalGeometryElement;

    using ParentGeometryElement = GeometryElement< nDim, nNodes >;
    using JacobianSized         = typename ParentGeometryElement::JacobianSized;
    using NSized                = typename ParentGeometryElement::NSized;
    using dNdXiSized            = typename ParentGeometryElement::dNdXiSized;
    using BSized                = typename ParentGeometryElement::BSized;
    using XiSized               = typename ParentGeometryElement::XiSized;
    using RhsSized              = Eigen::Matrix< double, sizeLoadVector, 1 >;
    using KeSizedMatrix         = Eigen::Matrix< double, sizeLoadVector, sizeLoadVector >;
    using USizedVector          = Eigen::Matrix< double, sizeDoFU, 1 >;
    using KSizedVector          = Eigen::Matrix< double, sizeDoFK, 1 >;
    /// @brief Strain operator in 3D Voigt notation, for every section.
    using B3DSized = Eigen::Matrix< double, 6, sizeDoFU >;
    /// @brief Values of the non-local fields at a quadrature point.
    using NonlocalValues = Eigen::Vector< double, nNonlocalVariables >;

    using Material          = Marmot::Materials::MaterialGradientEnhancedHypoElastic< nNonlocalVariables >;
    using MaterialResponse  = typename Material::response;
    using MaterialTangents  = typename Material::tangents;
    using MaterialIncrement = typename Material::increment;

    using EnergyTangentProvider = Marmot::Materials::GradientEnhancedHypoElasticEnergyTangentProvider<
      nNonlocalVariables >;
    using EnergyTangents = typename EnergyTangentProvider::energyTangents;

    using ParentGeometryElementK = GeometryElement< nDim, nNonLocalNodes >;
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
     * @brief Coefficients of the artificial bulk viscosity, from the named properties "bulk viscosity" and "bulk
     * viscosity damage degradation". The default is zero: no viscous stress.
     */
    BulkViscosity::Coefficients bulkViscosityCoefficients;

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
     * @details Holds the shape functions and their gradients, the integration weight and the material with its state
     * variables. The strain operator B is not stored, see strainOperatorAt(): it is mostly zeros and the explicit
     * kernel does not need it. Equal-order elements interpolate both fields with the same N and dNdX, which are stored
     * once, see N_K() and dNdX_K().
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
       * @brief Wave speed of the undamaged material, which the artificial bulk viscosity is scaled with.
       * @details The viscosity damps the highest frequency the mesh can carry, which the undamaged stiffness sets. It
       * is also the reference of the optional degradation with damage (BulkViscosity::degradationFactor()). Evaluated
       * on first use and then kept, since a wave speed costs a full material update.
       */
      std::optional< double > referenceWaveSpeed;

      /**
       * @brief Manager for per-quadrature-point state variables.
       * @details Stress and strain in 3D Voigt notation, the energies of the quadrature point, i.e. the energy
       * densities times J0xW, and at the end the state variables of the material.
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

        static int getNumberOfRequiredStateVarsQuadraturePointOnly() { return layout.nRequiredStateVars; }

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

      std::unique_ptr< Material > material;

      /// The material's energy tangent capability, nullptr if it has none
      const EnergyTangentProvider* energyTangentProvider = nullptr;

      int getNumberOfRequiredStateVarsQuadraturePointOnly()
      {
        return QPStateVarManager::getNumberOfRequiredStateVarsQuadraturePointOnly();
      }

      int getNumberOfRequiredStateVars()
      {
        return getNumberOfRequiredStateVarsQuadraturePointOnly() + material->getNumberOfRequiredStateVars();
      }

      void assignStateVars( double* stateVars, int nStateVars )
      {
        managedStateVars = std::make_unique< QPStateVarManager >( stateVars, nStateVars );
      }

      QuadraturePoint( XiSized xi, double weight )
        : xi( xi ), weight( weight ), detJ( 0.0 ), J0xW( 0.0 ), dNdX( dNdXiSized::Zero() ), N( NSized::Zero() ){};
    };

    /// Quadrature points owned by the element (one per integration point).
    std::vector< QuadraturePoint > qps;

    /**
     * @brief Construct element with ID, quadrature rule and section assumption.
     * @param elementID Unique element label.
     * @param quadratureRule Quadrature rule: family and degree of exactness.
     * @param sectionType Section assumption (2D/3D).
     * @throws std::invalid_argument if the section is not one of nDim dimensions.
     */
    GeneralGradientEnhancedDisplacementFiniteElement( int                        elementID,
                                                      Quadrature::QuadratureRule quadratureRule,
                                                      SectionType                sectionType );

    /** @brief Total number of required state variables for this element (sum over all quadrature points). */
    int getNumberOfRequiredStateVars() override;

    /** @brief The fields of each node: "displacement" and, at the nodes of the non-local field, "nonlocal damage",
     * "nonlocal damage 2", ..., or "strain symmetric" for six non-local variables. */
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

    /**
     * @brief Assign material section and instantiate per-quadrature-point materials.
     * @throws std::invalid_argument if energy gradient outputs are assigned and the material provides no energy
     * tangents; the element then keeps its material.
     */
    void assignProperty( const Marmot::Discretizations::MaterialSection& marmotElementProperty ) override;

    /**
     * @brief Assign a named element property.
     * @param propertyName "bulk viscosity" or "bulk viscosity damage degradation", both of the artificial bulk
     * viscosity: a numerical device, hence a property of the element and not of the material.
     * @param properties The linear and the quadratic coefficient \f$b_1, b_2\f$, or the exponent \f$n\f$ of the
     * degradation, see BulkViscosity::Coefficients.
     * @param nProperties Number of values, 2 or 1.
     * @throws std::invalid_argument for another name or number of values, and for a value that is negative or not
     * finite; the element is then unchanged.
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
     * diagonal of the element's bounding box, or a quadrature point at \f$r \leq 0\f$.
     */
    void initializeYourself() override;

    /**
     * @brief Factor between the volume and the reference area or length of the element at @p xi.
     * @param xi Parametric coordinates.
     * @return The thickness (plane stress and plane strain), \f$2\pi r(\boldsymbol{\xi})\f$ (axisymmetric), or 1
     * (solid).
     */
    double sectionFactorAt( const XiSized& xi ) const;

    /**
     * @brief Initialize state or materials.
     * @param state MarmotMaterialInitialization, GeostaticStress or MarmotMaterialStateVars.
     * @param values For GeostaticStress: [sigmaY(z1), y1, sigmaY(z2), y2, kx, kz].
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
    void computeDistributedLoad( Element::DistributedLoadTypes loadType,
                                 double*                       P,
                                 double*                       K,
                                 int                           elementFace,
                                 const double*                 load,
                                 const double*                 QTotal,
                                 double                        time,
                                 double                        dT ) override;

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
     * Stress, strain and tangents are those of the 3D material interface, for every section; the section enters through
     * the strain operator (strainOperatorAt()), the material update (plane stress or 3D) and \f$J_0 w\f$
     * (sectionFactorAt()). If energy gradient outputs are assigned, they are written too, see
     * assignEnergyGradientOutput().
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
     * @details The internal force of computeKernels() and, if assigned, the artificial bulk viscosity
     * (Marmot::Discretizations::Elements::BulkViscosity). Without tangents, the strain operator is not needed:
     * strainIncrementAt() and addInternalForceAt() give the same strain and force with fewer operations.
     * @param QTotal Total displacement vector in field-wise format: \f$\mathbf{q} = [\mathbf{\qu},
     * \mathbf{\qk}]^\mathsf{T}\f$.
     * @param dQ Incremental displacement.
     * @param Pe Internal force vector (accumulated).
     * @param time Time data forwarded to materials.
     * @param dT Time increment.
     */
    void computeKernelsExplicit( const double* QTotal, const double* dQ, double* Pe, double time, double dT ) override;

    /**
     * @brief Compute the consistent inertia: the mass matrix, and the micro-inertia of the non-local fields.
     * @param[out] M The inertia matrix.
     * @details \f$\sum_{p} \rho\, \mathbf{N}^\mathsf{T}\mathbf{N}\, J_0 w\f$ on the displacement block and
     * \f$\sum_{p} m_k\, \mathbf{N}_k^\mathsf{T}\mathbf{N}_k\, J_0 w\f$ on the non-local block. The points \f$p\f$ are
     * those of the full Gauss rule of the element's shape, also for an element with reduced integration, whose own rule
     * would leave the mass rank-deficient; density and micro-inertia are taken from the nearest quadrature point of the
     * element. See ConsistentMass.
     */
    void computeConsistentInertia( double* M ) override;

    /**
     * @brief Compute the lumped (diagonal) inertia: the mass, and the micro-inertia of the non-local fields.
     * @param[out] M Diagonal of the lumped inertia, in the element's dof order.
     * @details The row sums of the consistent mass matrix are negative at the corner nodes of a serendipity element.
     * The lumping scheme therefore takes the row sums of the shape functions
     * \f[
     * \hat{\mathbf{N}} = w\, \mathbf{N} + (1-w)\, \mathbf{N}_\mathrm{lin}, \qquad
     * M_i = \sum_{qp} \hat{N}_i\, \rho\, J_0\, w_{qp}\, ,
     * \f]
     * blended with those of the linear element on the same corner nodes. The weight \f$w\f$ is chosen such that all
     * masses are positive; the total mass does not depend on it. See MassLumping::manifoldBlendWeight() for the weight
     * and the references.
     *
     * The non-local block is lumped in the same way with the micro-inertia of the material,
     * MaterialGradientEnhancedHypoElastic::getNonlocalMicroInertia(). It is zero for a field without micro-inertia, by
     * which the solver recognizes a field that is first order in time.
     */
    void computeLumpedInertia( double* M ) override;

    /**
     * @brief Compute the lumped (diagonal) damping, the non-local viscosity of the material.
     * @param[out] C Diagonal of the lumped damping, in the element's dof order; zero on the displacement block.
     * @details Lumped like the inertia, computeLumpedInertia(). It integrates a non-local field that is first order in
     * time, and damps one with a micro-inertia.
     */
    void computeLumpedDamping( double* C ) override;

    /**
     * @brief Compute the critical time step for explicit dynamics.
     * @param[out] criticalTimeStep The smaller one of the limits of the displacement field and of the non-local fields.
     * @param[in] QTotal Total (current) degrees of freedom of the element.
     * @details The limit of the displacement field is \f$2 / \omega_{\max}\f$ of the element itself, with the strain
     * operator and the lumped mass it integrates with, and for an isotropic material with the largest P-wave modulus
     * \f$\rho c^2\f$ of the quadrature points; see Marmot::Discretizations::Elements::CriticalTimeStep.
     *
     * A non-local field with a micro-inertia \f$m_k\f$ has a limit of its own, with the operator
     * \f$\mathbf{K}_k = \sum_{qp} (\mathbf{N}_k^\mathsf{T} \mathbf{N}_k + c\, \partial_\mathbf{x}
     * \mathbf{N}_k^\mathsf{T}\, \partial_\mathbf{x} \mathbf{N}_k)\, J_0 w\f$ and the lumped micro-inertia
     * \f$\mathbf{M}_k\f$ and damping \f$\mathbf{C}_k\f$,
     * \f[ \Delta t = \min_i \frac{2}{\omega_i} \left( \sqrt{1 + \zeta_i^2} - \zeta_i \right), \qquad
     * \omega_i^2 = \frac{\sum_j |K_{k,ij}|}{M_{k,i}}, \qquad \zeta_i = \frac{C_{k,i}}{2\, M_{k,i}\, \omega_i}\, . \f]
     * \f$\max_i \omega_i^2\f$ bounds the largest eigenvalue of \f$\mathbf{M}_k^{-1} \mathbf{K}_k\f$ from above
     * (Gershgorin), so the limit is safe. A field without micro-inertia is first order in time; its limit is not
     * checked.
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
     * @details Supported for all sections (plane stress, plane strain, axisymmetric and solid) with a material that is
     * a Marmot::Materials::GradientEnhancedHypoElasticEnergyTangentProvider.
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

    /// @brief Number of spatial dimensions of the elements a section belongs to.
    static constexpr int dimensionOfSection( SectionType section ) { return section == Solid ? 3 : 2; }

    /**
     * @brief Check that a material provides energy tangents (EnergyTangentProvider).
     * @param material The material, may be nullptr.
     * @throws std::invalid_argument if there is no material or it provides no energy tangents.
     */
    void checkEnergyTangentsAreProvided( const Material* material ) const;

    /**
     * @brief Radius \f$r = x_1\f$ of a point of an axisymmetric element.
     * @param N The displacement shape functions at the point.
     * @return The radius.
     */
    double radiusAt( const NSized& N ) const
    {
      const Eigen::Map< const Eigen::Matrix< double, nDim, nNodes > > nodes( localGeometryElement.coordinates.data() );
      return nodes.row( 0 ).dot( N );
    }

    /**
     * @brief Strain operator in 3D Voigt notation.
     * @details The rows of the strains a section does not have are zero. The hoop strain of an axisymmetric element,
     * \f$\varepsilon_{\theta\theta} = u_r / r = \sum_i N_i / r\, u_{r,i}\f$, is the component 33.
     * @param qp The quadrature point.
     * @return The operator.
     */
    B3DSized strainOperatorAt( const QuadraturePoint& qp ) const
    {
      const BSized B = localGeometryElement.B( qp.dNdX );

      B3DSized B3D;
      for ( int j = 0; j < sizeDoFU; j++ )
        B3D.col( j ) = ContinuumMechanics::Voigt::make3DVoigt< ParentGeometryElement::voigtSize >( B.col( j ) );
      if ( sectionType == SectionType::Axisymmetric )
        B3D( 2, Eigen::seqN( 0, nNodes, nDim ) ) = qp.N / radiusAt( qp.N );
      return B3D;
    }

    /**
     * @brief Strain increment \f$\mathbf{B}\, \Delta\mathbf{\qu}\f$ of the explicit kernel, without forming the
     * operator (Marmot::Discretizations::Elements::SmallStrain).
     * @param qp The quadrature point.
     * @param dQU Incremental nodal displacements.
     * @return The strain increment in 3D Voigt notation.
     */
    Marmot::Math::Vector6d strainIncrementAt( const QuadraturePoint&                  qp,
                                              const Eigen::Ref< const USizedVector >& dQU ) const
    {
      Marmot::Math::Vector6d dE = ContinuumMechanics::Voigt::make3DVoigt< ParentGeometryElement::voigtSize >(
        SmallStrain::strainIncrement< nDim, nNodes >( dQU, qp.dNdX ) );
      if ( sectionType == SectionType::Axisymmetric )
        dE( 2 ) = SmallStrain::hoopStrainIncrement< nDim, nNodes >( dQU, qp.N, radiusAt( qp.N ) );
      return dE;
    }

    /**
     * @brief Add the internal force \f$\mathbf{B}^\mathsf{T} \sig\, J_0 w\f$ of the explicit kernel, without forming
     * the operator (Marmot::Discretizations::Elements::SmallStrain).
     * @param fU The internal force of the displacement field.
     * @param qp The quadrature point.
     * @param stress The stress to integrate, in 3D Voigt notation.
     */
    void addInternalForceAt( Eigen::Ref< USizedVector >    fU,
                             const QuadraturePoint&        qp,
                             const Marmot::Math::Vector6d& stress ) const
    {
      const auto sectionStress = ContinuumMechanics::Voigt::reduce3DVoigt< ParentGeometryElement::voigtSize >( stress );
      SmallStrain::addInternalForce< nDim, nNodes >( fU, qp.dNdX, sectionStress, qp.J0xW );
      if ( sectionType == SectionType::Axisymmetric )
        SmallStrain::addHoopInternalForce< nDim, nNodes >( fU, qp.N, radiusAt( qp.N ), stress( 2 ), qp.J0xW );
    }

    /**
     * @brief Values of the non-local fields at a quadrature point.
     * @param qp The quadrature point.
     * @param qK The nodal values of all non-local fields, field-wise.
     * @return \f$\mathbf{N}_k\, \mathbf{\qk}\f$ for each field.
     */
    NonlocalValues nonLocalFieldsAt( const QuadraturePoint& qp, const Eigen::Ref< const KSizedVector >& qK ) const
    {
      NonlocalValues K;
      for ( int n = 0; n < nNonlocalVariables; n++ )
        K( n ) = qp.N_K() * qK.segment( n * nNonLocalNodes, nNonLocalNodes );
      return K;
    }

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
     * (c\, \partial_\mathbf{x} \knl) \right) J_0 w\f$. The gradient of the field is formed first, which takes fewer
     * operations than the matrix \f$\partial_\mathbf{x}\mathbf{N}_k^\mathsf{T}\,\partial_\mathbf{x}\mathbf{N}_k\f$.
     * @param fK_n The residual block of the n-th non-local field.
     * @param qp The quadrature point.
     * @param n Index of the non-local field.
     * @param K_n The interpolated non-local field at the quadrature point.
     * @param res The material response, providing the local counterpart and the gradient coefficient.
     * @param qK The nodal values of all non-local fields, field-wise.
     */
    void addNonLocalResidualAt( Eigen::Ref< Eigen::Matrix< double, nNonLocalNodes, 1 > > fK_n,
                                const QuadraturePoint&                                   qp,
                                int                                                      n,
                                double                                                   K_n,
                                const MaterialResponse&                                  res,
                                const Eigen::Ref< const KSizedVector >&                  qK ) const
    {
      const Eigen::Matrix< double, nDim, 1 > gradK = nonLocalFieldGradientAt( qp, n, qK );

      fK_n += ( qp.N_K().transpose() * ( K_n - res.KLocal( n ) ) + qp.dNdX_K().transpose() * ( res.c( n ) * gradK ) ) *
              qp.J0xW;
    }

    /**
     * @brief The stored state of a quadrature point as the start of a material update.
     * @param qp The quadrature point.
     * @return The response, with a view on the material state variables.
     */
    MaterialResponse storedResponseAt( const QuadraturePoint& qp ) const
    {
      MaterialResponse res;
      res.stress = qp.managedStateVars->stress;
      res.KLocal.setZero();
      res.c.setZero();
      res.stateVars            = qp.managedStateVars->materialStateVars.data();
      res.elasticEnergyDensity = qp.managedStateVars->elasticStrainEnergy / qp.J0xW;
      res.dissipation          = qp.managedStateVars->dissipation / qp.J0xW;
      return res;
    }

    /**
     * @brief Store the result of a material update.
     * @param qp The quadrature point.
     * @param res The updated response.
     * @param dE The strain increment in 3D Voigt notation.
     */
    void storeResponseAt( QuadraturePoint& qp, const MaterialResponse& res, const Marmot::Math::Vector6d& dE )
    {
      qp.managedStateVars->stress              = res.stress;
      qp.managedStateVars->elasticStrainEnergy = res.elasticEnergyDensity * qp.J0xW;
      qp.managedStateVars->dissipation         = res.dissipation * qp.J0xW;
      qp.managedStateVars->totalStrainEnergy   = ( res.elasticEnergyDensity + res.dissipation ) * qp.J0xW;
      qp.managedStateVars->strain += dE;
    }

    /**
     * @brief The material update for the stress state of the section: plane stress, or 3D for all other sections.
     * @param qp The quadrature point.
     * @param[in,out] res The response.
     * @param[out] tan The tangents.
     * @param inc The increment.
     */
    void computeStressAt( const QuadraturePoint&   qp,
                          MaterialResponse&        res,
                          MaterialTangents&        tan,
                          const MaterialIncrement& inc ) const
    {
      if ( sectionType == SectionType::PlaneStress )
        qp.material->computePlaneStress( res, tan, inc );
      else
        qp.material->computeStress( res, tan, inc );
    }

    /**
     * @brief computeStressAt(), which also yields the energy tangents of the update.
     * @param qp The quadrature point.
     * @param[in,out] res The response.
     * @param[out] tan The tangents.
     * @param inc The increment.
     * @param[out] energyTan The energy tangents.
     */
    void computeStressWithEnergyTangentsAt( const QuadraturePoint&   qp,
                                            MaterialResponse&        res,
                                            MaterialTangents&        tan,
                                            const MaterialIncrement& inc,
                                            EnergyTangents&          energyTan ) const
    {
      if ( sectionType == SectionType::PlaneStress )
        qp.energyTangentProvider->computePlaneStressWithEnergyTangents( res, tan, inc, energyTan );
      else
        qp.energyTangentProvider->computeStressWithEnergyTangents( res, tan, inc, energyTan );
    }

    /**
     * @brief Add the energy gradients of a quadrature point to the assigned outputs.
     * @param qp The quadrature point.
     * @param B The strain operator, see strainOperatorAt().
     * @param energyTan The energy tangents of the material.
     */
    void addEnergyGradientsAt( const QuadraturePoint& qp, const B3DSized& B, const EnergyTangents& energyTan ) const;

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

    /// @brief Number of corner nodes, the nodes of the linear element of the same shape.
    static constexpr int nNodesLinear = MassLumping::nLinearNodes< nDim, nNodes >();
    /// @brief The linear element of the same shape.
    using LinearGeometryElement = GeometryElement< nDim, nNodesLinear >;

    /**
     * @brief Weight \f$w\f$ of the shape functions in blendedShapeFunctionsAt(), a property of the geometry alone.
     * @return MassLumping::manifoldBlendWeight() of this element.
     */
    double massLumpingWeight() const;

    /**
     * @brief Shape functions whose row sums give the lumped matrices, \f$\hat{\mathbf{N}} = w\, \mathbf{N} + (1-w)\,
     * \mathbf{N}_\mathrm{lin}\f$, see computeLumpedInertia().
     * @param qp The quadrature point.
     * @param weight The weight \f$w\f$, massLumpingWeight().
     * @return The blended shape functions of the displacement field.
     */
    NSized blendedShapeFunctionsAt( const QuadraturePoint& qp, double weight ) const
    {
      NSized N = weight * qp.N;
      N.template head< nNodesLinear >() += ( 1.0 - weight ) * LinearGeometryElement().N( qp.xi );
      return N;
    }

    /**
     * @brief The same for the non-local field: blended if it is interpolated like the displacements, and simply
     * \f$\mathbf{N}_k\f$ if it is linear, since the row sums of a linear element are positive.
     * @param qp The quadrature point.
     * @param weight The weight \f$w\f$, massLumpingWeight().
     * @return The blended shape functions of the non-local field.
     */
    NSizedK blendedNonLocalShapeFunctionsAt( const QuadraturePoint& qp, [[maybe_unused]] double weight ) const
    {
      if constexpr ( nonLocalSharesShapeFunctions )
        return blendedShapeFunctionsAt( qp, weight );
      else {
        static_assert( nNonLocalNodes == nNodesLinear,
                       "The lumped matrices need a non-local field that is either linear or interpolated like the "
                       "displacements." );
        return qp.N_K();
      }
    }

    /**
     * @brief Critical time step of the displacement field.
     * @param lumpedInertia The assembled lumped inertia of the element.
     * @return CriticalTimeStep::IsotropicElasticStiffnessBound with the largest wave speed of the quadrature points.
     */
    double criticalTimeStepOfTheDisplacementField( const RhsSized& lumpedInertia ) const;

    /**
     * @brief Critical time step of the non-local fields that carry a micro-inertia.
     * @param lumpedInertia The assembled lumped inertia of the element.
     * @param QTotal Total degrees of freedom.
     * @return The smallest one, infinity if no field carries a micro-inertia: a field that is first order in time is
     * not integrated by the central difference method.
     */
    double criticalTimeStepOfTheNonLocalFields( const RhsSized& lumpedInertia, const double* QTotal );

    /**
     * @brief The interaction parameters \f$c\f$ at the current state, from a material update without an increment,
     * since the material does not store them.
     * @param qp The quadrature point.
     * @param qK The nodal values of all non-local fields, field-wise.
     * @return The parameter of each field.
     */
    NonlocalValues interactionParametersAt( const QuadraturePoint&                  qp,
                                            const Eigen::Ref< const KSizedVector >& qK ) const
    {
      // the update works on a copy of the material's state, so it leaves no trace
      Eigen::VectorXd  stateVars = qp.managedStateVars->materialStateVars;
      MaterialResponse res       = storedResponseAt( qp );
      res.stateVars              = stateVars.data();

      const MaterialIncrement noIncrement = { Marmot::Math::Vector6d::Zero(),
                                              nonLocalFieldsAt( qp, qK ),
                                              NonlocalValues::Zero(),
                                              0.0,
                                              0.0 };
      qp.material->computeStressExplicit( res, noIncrement );
      return res.c;
    }

    /**
     * @brief Warn, once per element type, that a non-local field and not the displacement field bounds the time step:
     * the two are raised by different means.
     * @param nonLocalTimeStep The critical time step of the non-local fields.
     * @param displacementTimeStep The critical time step of the displacement field.
     */
    void warnThatTheNonLocalFieldGoverns( double nonLocalTimeStep, double displacementTimeStep ) const;
  };

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    GeneralGradientEnhancedDisplacementFiniteElement( int                        elementID,
                                                      Quadrature::QuadratureRule quadratureRule,
                                                      SectionType                sectionType )
    : elementProperties( nullptr, 0 ), elLabel( elementID ), sectionType( sectionType )
  {
    if ( dimensionOfSection( sectionType ) != nDim )
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": element " << elLabel
                                   << ": invalid section type; 2D elements are plane stress, plane strain or "
                                      "axisymmetric, 3D elements are solid." );

    for ( const auto& qpInfo :
          Quadrature::getQuadraturePoints( localGeometryElement.referenceDomain, quadratureRule ) ) {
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
    // Eigen's way to let a map view other data
    new ( &elementProperties ) Eigen::Map< const Eigen::VectorXd >( elementPropertiesInfo.elementProperties,
                                                                    elementPropertiesInfo.nElementProperties );
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    assignProperty( const Marmot::Discretizations::MaterialSection& section )
  {
    for ( QuadraturePoint& qp : qps ) {
      std::unique_ptr< Material > material( Marmot::Registry::MaterialGradientEnhancedHypoElasticFactory<
                                            nNonlocalVariables >::createMaterial( section.materialName,
                                                                                  section.materialProperties,
                                                                                  section.nMaterialProperties,
                                                                                  elLabel ) );

      // all points get the same material: an unsupported one is rejected at the first point, before any is replaced
      if ( dElasticEnergy_dQOutput )
        checkEnergyTangentsAreProvided( material.get() );

      qp.energyTangentProvider = dynamic_cast< const EnergyTangentProvider* >( material.get() );
      qp.material              = std::move( material );
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    assignProperty( const std::string& propertyName, const double* properties, int nProperties )
  {
    // checked before anything is assigned: a negative coefficient would feed energy into the solution, a negative
    // exponent would amplify the viscous stress as the material fails, and a NaN passes every other comparison
    const auto checkValues = [&]( int nExpected ) {
      const auto isAdmissible = []( double value ) { return std::isfinite( value ) && value >= 0.0; };
      if ( nProperties != nExpected || !std::all_of( properties, properties + nProperties, isAdmissible ) )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << "element " << elLabel << ": the property '" << propertyName << "' needs "
                                     << nExpected << " finite, non-negative value(s)." );
    };

    if ( propertyName == "bulk viscosity" ) {
      checkValues( 2 );
      bulkViscosityCoefficients.linear    = properties[0];
      bulkViscosityCoefficients.quadratic = properties[1];
    }
    else if ( propertyName == "bulk viscosity damage degradation" ) {
      checkValues( 1 );
      bulkViscosityCoefficients.degradation = properties[0];
    }
    else
      Element::assignProperty( propertyName, properties, nProperties );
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
    // a linear non-local field uses the first nodes: the corner nodes are listed before the mid-edge nodes
    nonLocalGeometryElement.assignNodeCoordinates( coordinates );
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    initializeYourself()
  {
    if ( sectionType == SectionType::Axisymmetric ) {
      const Eigen::Map< const Eigen::Matrix< double, 2, Eigen::Dynamic > >
        nodes( localGeometryElement.coordinates.data(), 2, nNodes );
      Spatial2D::Axisymmetric::checkNodesAreInTheMeridianHalfPlane( nodes, elLabel );
      for ( const QuadraturePoint& qp : qps )
        Spatial2D::Axisymmetric::checkRadiusOfQuadraturePoint( radiusAt( localGeometryElement.N( qp.xi ) ), elLabel );
    }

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

      qp.J0xW = qp.weight * qp.detJ * sectionFactorAt( qp.xi );
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  double GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    sectionFactorAt( const XiSized& xi ) const
  {
    switch ( sectionType ) {
    case SectionType::Solid: return 1.0;
    case SectionType::Axisymmetric: return 2.0 * Marmot::Math::Constants::Pi * radiusAt( localGeometryElement.N( xi ) );
    default: return elementProperties[0]; // thickness
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    computeKernels( const double* QTotal_, const double* dQ_, double* Pe_, double* Ke_, double time, double dT )
  {
    const Eigen::Map< const RhsSized > QTotal( QTotal_ );
    const Eigen::Map< const RhsSized > dQ( dQ_ );
    Eigen::Map< RhsSized >             Pe( Pe_ );
    Eigen::Map< KeSizedMatrix >        Ke( Ke_ );

    // incremental nodal displacements, and total and incremental nodal non-local fields
    const Eigen::Ref< const USizedVector > dQU( dQ.head( sizeDoFU ) );
    const Eigen::Ref< const KSizedVector > dQK( dQ.tail( sizeDoFK ) );
    const Eigen::Ref< const KSizedVector > qK( QTotal.tail( sizeDoFK ) );

    // residual
    Eigen::Ref< USizedVector > fU( Pe.head( sizeDoFU ) );
    Eigen::Ref< KSizedVector > fK( Pe.tail( sizeDoFK ) );

    // stiffness
    // [ kUU  kUK
    //   kKU  kKK ]
    Eigen::Ref< Eigen::Matrix< double, sizeDoFU, sizeDoFU > > kUU( Ke.topLeftCorner( sizeDoFU, sizeDoFU ) );
    Eigen::Ref< Eigen::Matrix< double, sizeDoFU, sizeDoFK > > kUK( Ke.topRightCorner( sizeDoFU, sizeDoFK ) );
    Eigen::Ref< Eigen::Matrix< double, sizeDoFK, sizeDoFU > > kKU( Ke.bottomLeftCorner( sizeDoFK, sizeDoFU ) );
    Eigen::Ref< Eigen::Matrix< double, sizeDoFK, sizeDoFK > > kKK( Ke.bottomRightCorner( sizeDoFK, sizeDoFK ) );

    const bool energyGradients = dElasticEnergy_dQOutput != nullptr;
    if ( energyGradients ) {
      Eigen::Map< RhsSized >( dElasticEnergy_dQOutput ).setZero();
      Eigen::Map< RhsSized >( dDissipation_dQOutput ).setZero();
    }

    for ( QuadraturePoint& qp : qps ) {

      const B3DSized     B      = strainOperatorAt( qp );
      const NSizedK&     N_K    = qp.N_K();
      const dNdXiSizedK& dNdX_K = qp.dNdX_K();

      const Marmot::Math::Vector6d dE = B * dQU;
      const NonlocalValues         K  = nonLocalFieldsAt( qp, qK );
      const NonlocalValues         dK = nonLocalFieldsAt( qp, dQK );

      const MaterialIncrement inc = { dE, K, dK, time, dT };
      MaterialResponse        res = storedResponseAt( qp );
      MaterialTangents        tan;

      if ( energyGradients ) {
        EnergyTangents energyTan;
        computeStressWithEnergyTangentsAt( qp, res, tan, inc, energyTan );
        addEnergyGradientsAt( qp, B, energyTan );
      }
      else
        computeStressAt( qp, res, tan, inc );

      fU += B.transpose() * res.stress * qp.J0xW;

      // B^T C B: Eigen's lazyProduct is the faster one for matrices of this size
      const Eigen::Matrix< double, sizeDoFU, 6 > BT_C = B.transpose() * tan.dStressddStrain;
      kUU += BT_C.lazyProduct( B ) * qp.J0xW;

      for ( int n = 0; n < nNonlocalVariables; n++ ) {
        const Eigen::Index                     idxN  = static_cast< Eigen::Index >( n ) * nNonLocalNodes;
        const Eigen::Matrix< double, nDim, 1 > gradK = nonLocalFieldGradientAt( qp, n, qK );

        addNonLocalResidualAt( fK.segment( idxN, nNonLocalNodes ), qp, n, K( n ), res, qK );

        kUK.block( 0, idxN, sizeDoFU, nNonLocalNodes ) += B.transpose() * tan.dStressddK.col( n ) * N_K * qp.J0xW;
        kKU.block( idxN, 0, nNonLocalNodes, sizeDoFU ) += ( dNdX_K.transpose() * gradK *
                                                              ( tan.dcddStrain.row( n ) * B ) -
                                                            N_K.transpose() * ( tan.dKLocalddStrain.row( n ) * B ) ) *
                                                          qp.J0xW;
        kKK.block( idxN, idxN, nNonLocalNodes, nNonLocalNodes ) += ( N_K.transpose() * N_K +
                                                                     res.c( n ) * dNdX_K.transpose() * dNdX_K ) *
                                                                   qp.J0xW;

        // the local driving variable and the interaction parameter of field n may depend on every field m
        for ( int m = 0; m < nNonlocalVariables; m++ ) {
          const Eigen::Index idxM = static_cast< Eigen::Index >( m ) * nNonLocalNodes;
          kKK.block( idxN, idxM, nNonLocalNodes, nNonLocalNodes ) += ( dNdX_K.transpose() * gradK * tan.dcddK( n, m ) -
                                                                       N_K.transpose() * tan.dKLocalddK( n, m ) ) *
                                                                     N_K * qp.J0xW;
        }
      }

      storeResponseAt( qp, res, dE );
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    computeKernelsExplicit( const double* QTotal_, const double* dQ_, double* Pe_, double time, double dT )
  {
    const Eigen::Map< const RhsSized > QTotal( QTotal_ );
    const Eigen::Map< const RhsSized > dQ( dQ_ );
    Eigen::Map< RhsSized >             Pe( Pe_ );

    const Eigen::Ref< const USizedVector > dQU( dQ.head( sizeDoFU ) );
    const Eigen::Ref< const KSizedVector > dQK( dQ.tail( sizeDoFK ) );
    const Eigen::Ref< const KSizedVector > qK( QTotal.tail( sizeDoFK ) );

    Eigen::Ref< USizedVector > fU( Pe.head( sizeDoFU ) );
    Eigen::Ref< KSizedVector > fK( Pe.tail( sizeDoFK ) );

    for ( QuadraturePoint& qp : qps ) {

      const Marmot::Math::Vector6d dE = strainIncrementAt( qp, dQU );
      const NonlocalValues         K  = nonLocalFieldsAt( qp, qK );
      const NonlocalValues         dK = nonLocalFieldsAt( qp, dQK );

      const MaterialIncrement inc = { dE, K, dK, time, dT };
      MaterialResponse        res = storedResponseAt( qp );

      if ( sectionType == SectionType::PlaneStress )
        qp.material->computePlaneStressExplicit( res, inc );
      else
        qp.material->computeStressExplicit( res, inc );

      /* The artificial bulk viscosity is added to the stress that is INTEGRATED, never to the one that is STORED: the
       * constitutive law must not see it and it must leave no trace in the state. With inactive coefficients it is
       * never evaluated. In plane stress the out-of-plane strain is not in the element's kinematics, so the trace is
       * over the in-plane components only and the term is approximate there; in the other sections it is the volumetric
       * strain increment.
       */
      Marmot::Math::Vector6d integratedStress = res.stress;
      if ( bulkViscosityCoefficients.areActive() )
        integratedStress.head< 3 >().array() += bulkViscousStress( qp, res, K, dE.head< 3 >().sum(), dT );

      addInternalForceAt( fU, qp, integratedStress );
      for ( int n = 0; n < nNonlocalVariables; n++ )
        addNonLocalResidualAt( fK.segment( n * nNonLocalNodes, nNonLocalNodes ), qp, n, K( n ), res, qK );

      storeResponseAt( qp, res, dE );
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    addEnergyGradientsAt( const QuadraturePoint& qp, const B3DSized& B, const EnergyTangents& energyTan ) const
  {
    const auto addGradient = [&]( double*                       gradient_,
                                  const Marmot::Math::Vector6d& dEnergyDensity_dStrain,
                                  const NonlocalValues&         dEnergyDensity_dK ) {
      Eigen::Map< RhsSized > gradient( gradient_ );
      gradient.head( sizeDoFU ) += B.transpose() * dEnergyDensity_dStrain * qp.J0xW;
      for ( int n = 0; n < nNonlocalVariables; n++ )
        gradient.segment( sizeDoFU + n * nNonLocalNodes, nNonLocalNodes ) += qp.N_K().transpose() *
                                                                             dEnergyDensity_dK( n ) * qp.J0xW;
    };

    addGradient( dElasticEnergy_dQOutput, energyTan.dElasticEnergyDensity_dStrain, energyTan.dElasticEnergyDensity_dK );
    addGradient( dDissipation_dQOutput, energyTan.dDissipation_dStrain, energyTan.dDissipation_dK );
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  double GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    bulkViscousStress( QuadraturePoint&        qp,
                       const MaterialResponse& res,
                       const NonlocalValues&   K,
                       double                  volumetricStrainIncrement,
                       double                  dT )
  {
    // The default argument asks for a non-local field of zero: the ratio of the two wave speeds below then measures the
    // damage that follows from the field, no matter in which increment the reference is evaluated.
    if ( !qp.referenceWaveSpeed )
      qp.referenceWaveSpeed = qp.material->getMaximumWaveSpeed( res );

    const double rho           = qp.material->getDensity( qp.managedStateVars->materialStateVars.data() );
    const double viscousStress = BulkViscosity::viscousStressFromIncrement( volumetricStrainIncrement,
                                                                            dT,
                                                                            rho,
                                                                            *qp.referenceWaveSpeed,
                                                                            qp.smallestElementExtent,
                                                                            bulkViscosityCoefficients );
    if ( !bulkViscosityCoefficients.isDegraded() )
      return viscousStress;

    // the current wave speed costs a material update, hence only on request
    const double currentWaveSpeed = qp.material->getMaximumWaveSpeed( res, K );
    return viscousStress * BulkViscosity::degradationFactor( currentWaveSpeed,
                                                             *qp.referenceWaveSpeed,
                                                             bulkViscosityCoefficients.degradation );
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    computeConsistentInertia( double* M_ )
  {
    Eigen::Map< KeSizedMatrix > M( M_ );
    M.setZero();

    for ( const auto& point : ConsistentMass::integrationRule( localGeometryElement.shape ) ) {
      const XiSized          xi        = point.xi;
      const QuadraturePoint& qp        = qps[ConsistentMass::nearestQuadraturePoint( point.xi, qps )];
      const double*          stateVars = qp.managedStateVars->materialStateVars.data();

      // at the point of the mass rule, not at the nearest quadrature point: 2 pi r varies over the element
      const double detJ = localGeometryElement.Jacobian( localGeometryElement.dNdXi( xi ) ).determinant();
      const double J0xW = point.weight * detJ * sectionFactorAt( xi );

      const auto   N   = localGeometryElement.NB( localGeometryElement.N( xi ) );
      const double rho = qp.material->getDensity( stateVars );
      M.topLeftCorner( sizeDoFU, sizeDoFU ) += N.transpose() * N * J0xW * rho;

      const NSizedK               N_K = nonLocalGeometryElement.N( xi );
      const std::vector< double > m_k = qp.material->getNonlocalMicroInertia( stateVars );
      for ( int n = 0; n < nNonlocalVariables; n++ ) {
        const int idx = sizeDoFU + n * nNonLocalNodes;
        M.template block< nNonLocalNodes, nNonLocalNodes >( idx, idx ) += N_K.transpose() * N_K * J0xW * m_k[n];
      }
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  double GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    massLumpingWeight() const
  {
    // the integrals of the shape functions, of the element and of its linear counterpart
    Eigen::VectorXd integralN       = Eigen::VectorXd::Zero( nNodes );
    Eigen::VectorXd integralNLinear = Eigen::VectorXd::Zero( nNodesLinear );
    for ( const QuadraturePoint& qp : qps ) {
      integralN += qp.N.transpose() * qp.J0xW;
      integralNLinear += LinearGeometryElement().N( qp.xi ).transpose() * qp.J0xW;
    }
    return MassLumping::manifoldBlendWeight( integralN, integralNLinear );
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    computeLumpedInertia( double* M_ )
  {
    Eigen::Map< RhsSized > M( M_ );
    M.setZero();

    const double weight = massLumpingWeight();
    for ( const QuadraturePoint& qp : qps ) {
      const double*               stateVars = qp.managedStateVars->materialStateVars.data();
      const double                rho       = qp.material->getDensity( stateVars );
      const std::vector< double > m_k       = qp.material->getNonlocalMicroInertia( stateVars );

      const NSized N = blendedShapeFunctionsAt( qp, weight );
      for ( int i = 0; i < nNodes; i++ )
        M.template segment< nDim >( i * nDim ).array() += N( i ) * qp.J0xW * rho;

      const NSizedK N_K = blendedNonLocalShapeFunctionsAt( qp, weight );
      for ( int n = 0; n < nNonlocalVariables; n++ )
        M.segment( sizeDoFU + n * nNonLocalNodes, nNonLocalNodes ) += N_K.transpose() * qp.J0xW * m_k[n];
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    computeLumpedDamping( double* C_ )
  {
    Eigen::Map< RhsSized > C( C_ );
    C.setZero();

    const double weight = massLumpingWeight();
    for ( const QuadraturePoint& qp : qps ) {
      const std::vector< double > eta = qp.material->getNonlocalViscosity(
        qp.managedStateVars->materialStateVars.data() );

      const NSizedK N_K = blendedNonLocalShapeFunctionsAt( qp, weight );
      for ( int n = 0; n < nNonlocalVariables; n++ )
        C.segment( sizeDoFU + n * nNonLocalNodes, nNonLocalNodes ) += N_K.transpose() * qp.J0xW * eta[n];
    }
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    computeCriticalTimeStepForExplicitDynamics( double& criticalTimeStep, const double* QTotal )
  {
    // the inertia as assembled, so that the time step belongs to the mass that is integrated
    RhsSized lumpedInertia;
    computeLumpedInertia( lumpedInertia.data() );

    const double displacementTimeStep = criticalTimeStepOfTheDisplacementField( lumpedInertia );
    const double nonLocalTimeStep     = criticalTimeStepOfTheNonLocalFields( lumpedInertia, QTotal );
    criticalTimeStep                  = std::min( displacementTimeStep, nonLocalTimeStep );

    if ( nonLocalTimeStep < displacementTimeStep )
      warnThatTheNonLocalFieldGoverns( nonLocalTimeStep, displacementTimeStep );
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  double GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    criticalTimeStepOfTheDisplacementField( const RhsSized& lumpedInertia ) const
  {
    CriticalTimeStep::IsotropicElasticStiffnessBound stiffnessBound( sizeDoFU );
    double                                           pWaveModulus = 0.0;
    for ( int i = 0; i < static_cast< int >( qps.size() ); i++ ) {
      const QuadraturePoint& qp = qps[i];
      stiffnessBound.addQuadraturePoint( strainOperatorAt( qp ), 3, qp.J0xW );

      const double c   = qp.material->getMaximumWaveSpeed( storedResponseAt( qp ) );
      const double rho = qp.material->getDensity( qp.managedStateVars->materialStateVars.data() );
      pWaveModulus = std::max( pWaveModulus, CriticalTimeStep::pWaveModulusOfQuadraturePoint( rho, c, elLabel, i ) );
    }
    return stiffnessBound.criticalTimeStep( lumpedInertia.head( sizeDoFU ), pWaveModulus );
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  double GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    criticalTimeStepOfTheNonLocalFields( const RhsSized& lumpedInertia, const double* QTotal_ )
  {
    double criticalTimeStep = std::numeric_limits< double >::infinity();
    if ( !( lumpedInertia.tail( sizeDoFK ).array() > 0.0 ).any() )
      return criticalTimeStep;

    RhsSized lumpedDamping;
    computeLumpedDamping( lumpedDamping.data() );

    const Eigen::Map< const RhsSized > QTotal( QTotal_ );

    // N_k^T N_k + c dN_k^T dN_k of each field, one below the other
    Eigen::Matrix< double, sizeDoFK, nNonLocalNodes > K = Eigen::Matrix< double, sizeDoFK, nNonLocalNodes >::Zero();
    for ( const QuadraturePoint& qp : qps ) {
      const NonlocalValues c = interactionParametersAt( qp, QTotal.tail( sizeDoFK ) );
      for ( int n = 0; n < nNonlocalVariables; n++ )
        K.middleRows( n * nNonLocalNodes, nNonLocalNodes ) += ( qp.N_K().transpose() * qp.N_K() +
                                                                c( n ) * qp.dNdX_K().transpose() * qp.dNdX_K() ) *
                                                              qp.J0xW;
    }

    for ( int i = 0; i < sizeDoFK; i++ ) {
      const double m = lumpedInertia( sizeDoFU + i );
      if ( m <= 0.0 )
        continue; // a field without micro-inertia next to one with it

      // Gershgorin: the largest sum of the absolute values in a row of M^-1 K bounds its largest eigenvalue omega^2
      const double omega = std::sqrt( K.row( i ).cwiseAbs().sum() / m );
      // the damping lowers the limit of the central difference method
      const double zeta = 0.5 * ( lumpedDamping( sizeDoFU + i ) / m ) / omega;
      criticalTimeStep  = std::min( criticalTimeStep, 2.0 / omega * ( std::sqrt( 1.0 + zeta * zeta ) - zeta ) );
    }
    return criticalTimeStep;
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    warnThatTheNonLocalFieldGoverns( double nonLocalTimeStep, double displacementTimeStep ) const
  {
    static std::atomic< bool > alreadyWarned{ false }; // atomic: the elements may be evaluated in parallel
    if ( alreadyWarned.exchange( true ) )
      return;

    Marmot::Utilities::Journal::
      warningToMSG( Marmot::Utilities::MakeString()
                    << "element " << elLabel << ": the critical time step is bounded by the NON-LOCAL field ("
                    << nonLocalTimeStep << " s), not by the displacement field (" << displacementTimeStep
                    << " s). Mass scaling cannot raise it, since no density enters that bound: raise the micro-inertia "
                       "m_k of the material, and its non-local viscosity eta with it, since m_k <= eta^2/4. Reported "
                       "once per element type." );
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
      for ( const QuadraturePoint& qp : qps )
        checkEnergyTangentsAreProvided( qp.material.get() );

    dElasticEnergy_dQOutput = dElasticEnergy_dQ;
    dDissipation_dQOutput   = dDissipation_dQ;
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    checkEnergyTangentsAreProvided( const Material* material ) const
  {
    if ( !dynamic_cast< const EnergyTangentProvider* >( material ) )
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": element " << elLabel
                                   << ": energy gradients need a material that provides energy tangents "
                                      "(Marmot::Materials::GradientEnhancedHypoElasticEnergyTangentProvider)." );
  }

  template < int nDim, int nNodes, int nNonlocalVariables, int nNonLocalNodes >
  void GeneralGradientEnhancedDisplacementFiniteElement< nDim, nNodes, nNonlocalVariables, nNonLocalNodes >::
    computeDistributedLoad( Element::DistributedLoadTypes  loadType,
                            double*                        P,
                            [[maybe_unused]] double*       K,
                            int                            elementFace,
                            const double*                  load,
                            [[maybe_unused]] const double* QTotal,
                            [[maybe_unused]] double        time,
                            [[maybe_unused]] double        dT )
  {

    Eigen::Map< RhsSized >     P_( P );
    Eigen::Ref< USizedVector > fU( P_.head( sizeDoFU ) );

    switch ( loadType ) {

    case Element::Pressure: {
      const double p = load[0];

      BoundaryElement boundaryEl( localGeometryElement.shape,
                                  elementFace,
                                  nDim,
                                  localGeometryElement.coordinates,
                                  sectionType == SectionType::Axisymmetric );

      Eigen::VectorXd Pk = -p * boundaryEl.computeSurfaceNormalVectorialLoadVector();

      // the boundary element of an axisymmetric element integrates over the ring
      if ( sectionType == SectionType::PlaneStress || sectionType == SectionType::PlaneStrain )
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
    case Element::GeostaticStress: {
      for ( QuadraturePoint& qp : qps ) {

        const XiSized coordAtGauss = localGeometryElement.NB( localGeometryElement.N( qp.xi ) ) *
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
    case Element::MarmotMaterialStateVars: {
      throw std::invalid_argument( "Please use initializeStateVars directly on material" );
    }
    case Element::MarmotMaterialInitialization: {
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
