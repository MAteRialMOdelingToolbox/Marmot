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
#include "Marmot/BeamFiberSection.h"
#include "Marmot/MarmotElement.h"
#include "Marmot/MarmotElementProperty.h"
#include "Marmot/MarmotExceptions.h"
#include "Marmot/MarmotFiniteElement.h"
#include "Marmot/MarmotStateVarVectorManager.h"
#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

namespace Marmot::Discretizations::Elements {

  /**
   * @class Marmot::Discretizations::Elements::BeamElement
   * @brief Euler-Bernoulli beam (frame) element in two or three spatial dimensions with 2 or 3 nodes, geometrically
   * linear, with a fiber section (BeamFiberSection) for any hypoelastic material of Marmot.
   *
   * @tparam nDim   number of spatial dimensions: 2 (nodal dofs \f$u_x, u_y, \theta_z\f$) or 3 (nodal dofs
   *                \f$u_x, u_y, u_z, \theta_x, \theta_y, \theta_z\f$)
   * @tparam nNodes 2 (linear) or 3 (quadratic; node order end, end, mid as Bar3; the mid node must lie at the middle
   *                of the straight beam)
   *
   * Node fields: @b displacement and @b rotation (2D: one rotation about the out-of-plane axis; 3D: the rotation
   * vector). The dofs are ordered node by node, displacement before rotation.
   *
   * @par Kinematics
   * In the local frame \f$( \boldsymbol{e}_1, \boldsymbol{e}_2, \boldsymbol{e}_3 )\f$ (\f$\boldsymbol{e}_1\f$ along
   * the axis from node 1 to node 2, section coordinates \f$y, z\f$) the axial displacement \f$u\f$ and the twist
   * \f$\varphi\f$ are interpolated by the Lagrange polynomials of the nodes (linear or quadratic), the transverse
   * displacements \f$v, w\f$ by the Hermite polynomials of the nodal values and the nodal rotations
   * \f$\theta_z = v'\f$ and \f$\theta_y = - w'\f$ (cubic for 2 nodes, quintic for 3 nodes; Euler-Bernoulli: no shear
   * deformation, no shear locking). The generalized strains are \f$\varepsilon_0 = u'\f$, \f$\kappa_y = -w''\f$,
   * \f$\kappa_z = v''\f$ and \f$\chi = \varphi'\f$ (2D: \f$\varepsilon_0\f$ and \f$\kappa = \kappa_z\f$). For a linear
   * elastic material, the 2-node element reproduces the exact nodal values of a beam loaded at its nodes, the 3-node
   * element also the exact deflection of a beam under a uniform line load (quartic).
   *
   * Integration along the axis: 3 Gauss points (2 nodes, exact to degree 5), 4 Gauss points (3 nodes, degree 7). The
   * curvature is linear (2 nodes) or cubic (3 nodes) along the axis, so the elastic stiffness is a polynomial of degree
   * 2 or 6 and the consistent line load (Hermite times constant) one of degree 3 or 5: both are integrated exactly.
   * For 2 nodes, 2 points would suffice for elastic beams; the third one, at the middle, gives a plastic zone one more
   * section to form in.
   *
   * Geometrically linear: rotations must remain small. The section (BeamFiberSection) is independent of the
   * kinematics, so a co-rotational variant only has to provide the generalized strains of its co-rotated frame and
   * the corresponding (geometric) tangent.
   *
   * @par Section and material
   * Every integration point along the axis has its own BeamFiberSection; every fiber has
   * its own material instance (created by name through the hypoelastic material factory from the
   * Marmot::Discretizations::MaterialSection) and state. 2D fibers are in uniaxial stress
   * (Marmot::Materials::MaterialHypoElastic::computeUniaxialStress), 3D fibers additionally carry the torsional shear
   * strains, in the beam stress state \f$\sigma_{22} = \sigma_{33} = \sigma_{23} = 0\f$
   * (BeamFiberSection::computeFiberStress3D()). The torsional shear strains are scaled so that
   * the section has the torsional stiffness \f$GJ\f$ of the given torsion constant: the torque is right for any
   * section, but the fiber shear stresses are Saint-Venant stresses only for circles and tubes (for a square of side
   * \f$a\f$: \f$0.46\,G a \chi\f$ at the middle of a side instead of \f$0.68\,G a \chi\f$, \f$0.65\,G a \chi\f$ at the
   * corners instead of 0).
   *
   * Element properties: the section is given by its integration points (any shape; the element knows no shapes):
   * - 2D: \f$[ n, y_1, A_1, \dots, y_n, A_n ]\f$, \f$y\f$ in the plane, normal to the axis (\f$\boldsymbol{e}_2 =
   *   \boldsymbol{e}_z \times \boldsymbol{e}_1\f$).
   * - 3D: \f$[ v_x, v_y, v_z, J, n, y_1, z_1, A_1, \dots, y_n, z_n, A_n ]\f$ with the orientation vector
   *   \f$\boldsymbol{v}\f$, whose part normal to the axis is the local \f$y\f$ axis \f$\boldsymbol{e}_2\f$
   *   (\f$\boldsymbol{e}_3 = \boldsymbol{e}_1 \times \boldsymbol{e}_2\f$), and the torsion constant \f$J\f$.
   *
   * The section coordinates are measured from the beam axis (the line through the nodes): a section whose centroid is
   * off the axis is an eccentric beam. The materials see the characteristic length \f$L/n_\mathrm{qp}\f$ (\f$L/3\f$ for
   * 2 nodes, \f$L/4\f$ for 3 nodes), the length one quadrature point represents.
   *
   * Quadrature point states: 2D: @b normal force, @b bending moment, @b axial strain, @b curvature; 3D: @b normal
   * force, @b bending moments (\f$M_y, M_z\f$), @b torque, @b axial strain, @b curvatures (\f$\kappa_y, \kappa_z\f$),
   * @b twist rate; both: @b section forces and @b section strains (all components), @b elastic energy, @b dissipation
   * (integrated over the quadrature point's volume). The state of fiber \f$k\f$ is accessible as "fiber k stress"
   * (\f$\sigma_{11}, \sigma_{12}, \sigma_{13}\f$) or "fiber k <material state name>".
   *
   * Not implemented: distributed (surface) loads, inertia.
   */
  template < int nDim, int nNodes >
  class BeamElement : public Marmot::Discretizations::Elements::Element {

    static_assert( nDim == 2 || nDim == 3, "BeamElement: nDim must be 2 or 3" );
    static_assert( nNodes == 2 || nNodes == 3, "BeamElement: nNodes must be 2 or 3" );

  public:
    using Section = BeamFiberSection< nDim >;

    static constexpr int nHermite       = 2 * nNodes; ///< transverse dofs (value and slope per node)
    static constexpr int nRotations     = nDim == 2 ? 1 : 3;
    static constexpr int nDofPerNode    = nDim + nRotations;
    static constexpr int sizeLoadVector = nNodes * nDofPerNode;
    static constexpr int nGeneralized   = Section::nGeneralized;
    static constexpr int nHeader        = nDim == 2 ? 1 : 5; ///< properties before the section points
    static constexpr int pointStride    = nDim == 2 ? 2 : 3; ///< properties per section point

    using VectorDim  = Eigen::Matrix< double, nDim, 1 >;
    using MatrixDim  = Eigen::Matrix< double, nDim, nDim >;
    using RhsSized   = Eigen::Matrix< double, sizeLoadVector, 1 >;
    using KSized     = Eigen::Matrix< double, sizeLoadVector, sizeLoadVector >;
    using BSized     = Eigen::Matrix< double, nGeneralized, sizeLoadVector >;
    using VectorGen  = typename Section::VectorGen;
    using MatrixGen  = typename Section::MatrixGen;
    using InterpSize = Eigen::Matrix< double, nDim, sizeLoadVector >;
    /// local rotations: theta_z (2D); theta_x = twist, theta_y, theta_z (3D)
    using RotationInterpSize = Eigen::Matrix< double, nRotations, sizeLoadVector >;

    /**
     * @brief The state of a quadrature point: the named entries of the class documentation, followed by the state of
     * the fiber section.
     */
    class QpStateVarManager : public Marmot::Utilities::StateVarVectorManager {

      /// @cond INTERNAL

      // the layout of the state of a point (names and lengths), see the class documentation
      inline const static auto layout = makeLayout(
        nDim == 2 ? std::vector< StateVarEntryDefinition >{ { "normal force", 1 },
                                                            { "bending moment", 1 },
                                                            { "axial strain", 1 },
                                                            { "curvature", 1 },
                                                            { "elastic energy", 1 },
                                                            { "dissipation", 1 } }
                  : std::vector< StateVarEntryDefinition >{ { "normal force", 1 },
                                                            { "bending moments", 2 },
                                                            { "torque", 1 },
                                                            { "axial strain", 1 },
                                                            { "curvatures", 2 },
                                                            { "twist rate", 1 },
                                                            { "elastic energy", 1 },
                                                            { "dissipation", 1 } } );

      /// @endcond

    public:
      Eigen::Map< VectorGen > sectionForces;  ///< all section forces (from "normal force" on)
      Eigen::Map< VectorGen > sectionStrains; ///< all section strains (from "axial strain" on)
      double&                 elasticEnergy;  ///< elastic energy, integrated over the point's volume
      double&                 dissipation;    ///< dissipation, integrated over the point's volume
      double*                 sectionState;   ///< the state of the fiber section

      /// Number of state variables of the point itself, without the state of the section
      static int getNumberOfRequiredStateVars() { return layout.nRequiredStateVars; }

      /// @param[in] stateVars The state of the point (owned by the host).
      explicit QpStateVarManager( double* stateVars )
        : Marmot::Utilities::StateVarVectorManager( stateVars, layout ),
          sectionForces( &find( "normal force" ) ),
          sectionStrains( &find( "axial strain" ) ),
          elasticEnergy( find( "elastic energy" ) ),
          dissipation( find( "dissipation" ) ),
          sectionState( stateVars + layout.nRequiredStateVars )
      {
      }
    };

    /// A quadrature point along the axis, with its own fiber section
    struct QuadraturePoint {
      const double                         xi;       ///< parent coordinate in [-1, 1]
      const double                         weight;   ///< Gauss weight
      BSized                               B;        ///< generalized strains of the global dofs
      double                               dV = 0.0; ///< length x weight / 2
      std::unique_ptr< QpStateVarManager > state;    ///< the state of this point, set by assignStateVars
      Section                              section;  ///< the fibers with their materials
      QuadraturePoint( double xi, double weight ) : xi( xi ), weight( weight ) {}
    };

    /// Element label
    const int elLabel;

    /// Element properties, see the class documentation
    Eigen::Map< const Eigen::VectorXd > elementProperties;
    /// Reference nodal coordinates, [dim, node]
    Eigen::Map< const Eigen::Matrix< double, nDim, nNodes > > coordinates;

    /// Length of the element
    double length = 0.0;
    /// Rows: the local axes e1, e2(, e3) in global coordinates
    MatrixDim R = MatrixDim::Identity();
    /// Global -> local dof transformation
    KSized globalToLocalDofs = KSized::Identity();
    /// The quadrature points along the axis
    std::vector< QuadraturePoint > qps;

    /// The material section, a copy kept to create the fiber materials once the fibers exist
    std::string           materialName;
    std::vector< double > materialProperties;

    /// Degree of exactness of the Gauss rule along the axis (3 points for 2 nodes, 4 points for 3 nodes)
    static constexpr int quadratureDegree = nNodes == 2 ? 5 : 7;

    /// The parametric coordinates s in [0, 1] of the nodes (end, end, mid)
    static constexpr std::array< double, 3 > nodeS = { 0.0, 1.0, 0.5 };

    /// The coefficients of the Hermite polynomials in the monomials s^k: column 2a for the value at node a, column 2a+1
    /// for the slope dv/ds at node a
    Eigen::Matrix< double, nHermite, nHermite > hermiteCoefficients;

    explicit BeamElement( int elementID )
      : elLabel( elementID ), elementProperties( nullptr, 0 ), coordinates( nullptr )
    {
      // the quadrature along the axis (see the class documentation for the degrees): 3 Gauss points for 2 nodes, 4
      // for 3 nodes
      using namespace Marmot::Discretizations::Elements::Quadrature;
      for ( const auto& point : getQuadraturePoints( ReferenceDomain::Line, gaussExactToDegree( quadratureDegree ) ) )
        qps.emplace_back( point.xi( 0 ), point.weight );

      Eigen::Matrix< double, nHermite, nHermite > M = Eigen::Matrix< double, nHermite, nHermite >::Zero();
      for ( int a = 0; a < nNodes; a++ )
        for ( int k = 0; k < nHermite; k++ ) {
          M( 2 * a, k )     = std::pow( nodeS[a], k );
          M( 2 * a + 1, k ) = k == 0 ? 0.0 : k * std::pow( nodeS[a], k - 1 );
        }
      hermiteCoefficients = M.inverse();
    }

    /**
     * @brief The Hermite polynomials or their derivative w.r.t. s at s, ordered as the columns of hermiteCoefficients.
     *
     * @details \f$\mathbf{H}(s) = \mathbf{m}(s)^\mathsf{T} \mathbf{M}^{-1}\f$ with the monomials
     * \f$\mathbf{m}(s) = [1, s, s^2, \dots]\f$ and the matrix \f$\mathbf{M}\f$ of their values and slopes at the
     * nodes. For 2 nodes these are the cubic functions (value at node 1, slope at node 1, value at node 2, slope at
     * node 2) \f$1 - 3s^2 + 2s^3\f$, \f$s - 2s^2 + s^3\f$, \f$3s^2 - 2s^3\f$, \f$-s^2 + s^3\f$ (the slope functions
     * are w.r.t. s; the element multiplies them by L for the slope w.r.t. x).
     * @param[in] s          The parameter \f$s \in [0, 1]\f$ along the axis.
     * @param[in] derivative The order d of the derivative: \f$d^d s^k / ds^d = k! / (k - d)!\, s^{k-d}\f$.
     * @return The row of the nHermite functions (or their derivatives).
     */
    Eigen::Matrix< double, 1, nHermite > hermite( double s, int derivative ) const
    {
      Eigen::Matrix< double, 1, nHermite > monomials = Eigen::Matrix< double, 1, nHermite >::Zero();
      for ( int k = derivative; k < nHermite; k++ ) {
        double fallingFactorial = 1.0; // k! / (k - d)!
        for ( int j = 0; j < derivative; j++ )
          fallingFactorial *= k - j;
        monomials( k ) = fallingFactorial * std::pow( s, k - derivative );
      }
      return monomials * hermiteCoefficients;
    }

    /// The Lagrange shape functions and their derivatives w.r.t. s at s (node order end, end, mid)
    static std::pair< Eigen::Matrix< double, 1, nNodes >, Eigen::Matrix< double, 1, nNodes > > lagrange( double s )
    {
      const double xi = 2 * s - 1;
      if constexpr ( nNodes == 2 )
        return { Marmot::Discretizations::Elements::Spatial1D::Bar2::N( xi ),
                 2 * Marmot::Discretizations::Elements::Spatial1D::Bar2::dNdXi( xi ) };
      else
        return { Marmot::Discretizations::Elements::Spatial1D::Bar3::N( xi ),
                 2 * Marmot::Discretizations::Elements::Spatial1D::Bar3::dNdXi( xi ) };
    }

    /// The number of state variables of one quadrature point: the own ones (section forces and strains, energy,
    /// dissipation) and those of the section (all fibers)
    int nQpStateVars() const
    {
      return QpStateVarManager::getNumberOfRequiredStateVars() + qps[0].section.getNumberOfRequiredStateVars();
    }

    /// The number of state variables; it is known once both the element properties (the fibers) and the material
    /// section (the fiber materials) have been assigned, in either order
    int getNumberOfRequiredStateVars() override
    {
      if ( !qps[0].section.hasMaterials() )
        throw std::logic_error( Marmot::Utilities::MakeString()
                                << __PRETTY_FUNCTION__ << ": element " << elLabel
                                << ": assign the element properties and the material section first" );
      return static_cast< int >( qps.size() ) * nQpStateVars();
    }

    std::vector< std::vector< std::string > > getNodeFields() override
    {
      return std::vector< std::vector< std::string > >( nNodes, { "displacement", "rotation" } );
    }

    std::vector< int > getDofIndicesPermutationPattern() override
    {
      std::vector< int > pattern( sizeLoadVector );
      for ( int i = 0; i < sizeLoadVector; i++ )
        pattern[i] = i;
      return pattern;
    }

    int getNNodes() override { return nNodes; }

    int getNSpatialDimensions() override { return nDim; }

    int getNDofPerElement() override { return sizeLoadVector; }

    std::string getElementShape() override { return nNodes == 2 ? "bar2" : "bar3"; }

    void assignStateVars( double* stateVars, int nStateVars ) override
    {
      if ( nStateVars < getNumberOfRequiredStateVars() )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": too few state variables" );
      for ( size_t i = 0; i < qps.size(); i++ )
        qps[i].state = std::make_unique< QpStateVarManager >( stateVars + i * nQpStateVars() );
    }

    void assignProperty( const ElementProperties& property ) override
    {
      const int n = property.nElementProperties >= nHeader
                      ? static_cast< int >( property.elementProperties[nHeader - 1] )
                      : -1;
      if ( n < 1 || property.nElementProperties != nHeader + pointStride * n )
        throw std::invalid_argument(
          Marmot::Utilities::MakeString()
          << __PRETTY_FUNCTION__ << ": element " << elLabel << ": the properties of a beam in " << nDim << "D are "
          << ( nDim == 2 ? "[n, y_1, A_1, ...]" : "[vx, vy, vz, J, n, y_1, z_1, A_1, ...]" ) );
      new ( &elementProperties )
        Eigen::Map< const Eigen::VectorXd >( property.elementProperties, property.nElementProperties );

      // the fibers depend only on the properties: create them here, so that the number of state variables is known
      // before initializeYourself(), whatever order the host calls the interface in
      const double J = nDim == 3 ? elementProperties[3] : 0.0;
      for ( auto& qp : qps ) {
        try {
          qp.section.setFibers( elementProperties.data() + nHeader, nSectionPoints(), J );
        }
        catch ( const std::invalid_argument& e ) {
          throw std::invalid_argument( Marmot::Utilities::MakeString() << "element " << elLabel << ": " << e.what() );
        }
      }
      createMaterials();
    }

    void assignProperty( const Marmot::Discretizations::MaterialSection& section ) override
    {
      materialName = section.materialName;
      materialProperties.assign( section.materialProperties, section.materialProperties + section.nMaterialProperties );
      createMaterials();
    }

    /// one material per fiber, as soon as both the fibers (element properties) and the material section are known
    void createMaterials()
    {
      if ( materialName.empty() || qps[0].section.fibers.empty() )
        return;
      for ( auto& qp : qps )
        qp.section.createMaterials( materialName,
                                    materialProperties.data(),
                                    static_cast< int >( materialProperties.size() ),
                                    elLabel );
      setCharacteristicLength();
    }

    /// the characteristic length L / n_qp of the fiber materials, as soon as both the materials and the length
    /// (initializeYourself) are known: the host may assign the material section before or after initializing
    void setCharacteristicLength()
    {
      if ( length <= 0 || !qps[0].section.hasMaterials() )
        return;
      for ( auto& qp : qps )
        qp.section.setCharacteristicLength( length / static_cast< double >( qps.size() ) );
    }

    void assignNodeCoordinates( const double* coords ) override
    {
      new ( &coordinates ) Eigen::Map< const Eigen::Matrix< double, nDim, nNodes > >( coords );
    }

    /// The number of section points
    int nSectionPoints() const { return static_cast< int >( elementProperties[nHeader - 1] ); }

    /// The cross section area (the sum of the areas of the section points)
    double area() const { return qps[0].section.integrals()[0]; }

    /// The local displacements [u, v(, w)] at the parent coordinate xi in terms of the global dofs
    InterpSize displacementInterpolation( double xi ) const
    {
      const double s                               = 0.5 * ( xi + 1 );
      const auto [N, dNds]                         = lagrange( s );
      const Eigen::Matrix< double, 1, nHermite > H = hermite( s, 0 );

      InterpSize N_ = InterpSize::Zero();
      for ( int a = 0; a < nNodes; a++ ) {
        const int    i  = a * nDofPerNode;
        const double Hv = H( 2 * a ), Ht = length * H( 2 * a + 1 ); // the slope dof is dv/dx = dv/ds / L
        N_( 0, i ) = N( a );
        if constexpr ( nDim == 2 ) {
          N_( 1, i + 1 ) = Hv, N_( 1, i + 2 ) = Ht;
        }
        else {
          N_( 1, i + 1 ) = Hv, N_( 1, i + 5 ) = Ht;  // v with theta_z = v'
          N_( 2, i + 2 ) = Hv, N_( 2, i + 4 ) = -Ht; // w with theta_y = -w'
        }
      }
      return N_ * globalToLocalDofs;
    }

    /**
     * @brief The local rotations at the parent coordinate xi in terms of the global dofs.
     * @details 2D: \f$\theta_z = v'\f$; 3D: \f$[\varphi, \theta_y, \theta_z] = [\varphi, -w', v']\f$ (twist linear
     * or quadratic, slopes from the Hermite functions).
     * @param[in] xi The parent coordinate in [-1, 1].
     * @return The interpolation of the local rotations.
     */
    RotationInterpSize rotationInterpolation( double xi ) const
    {
      const double s                                   = 0.5 * ( xi + 1 );
      const auto [N, dNds]                             = lagrange( s );
      const Eigen::Matrix< double, 1, nHermite > dH_ds = hermite( s, 1 );

      RotationInterpSize Nr = RotationInterpSize::Zero();
      for ( int a = 0; a < nNodes; a++ ) {
        const int    i  = a * nDofPerNode;
        const double dv = dH_ds( 2 * a ) / length, dt = dH_ds( 2 * a + 1 ); // d/dx of the value and slope parts
        if constexpr ( nDim == 2 ) {
          Nr( 0, i + 1 ) = dv, Nr( 0, i + 2 ) = dt;                         // theta_z = v'
        }
        else {
          Nr( 0, i + 3 ) = N( a );                   // twist
          Nr( 1, i + 2 ) = -dv, Nr( 1, i + 4 ) = dt; // theta_y = -w'
          Nr( 2, i + 1 ) = dv, Nr( 2, i + 5 ) = dt;  // theta_z = v'
        }
      }
      return Nr * globalToLocalDofs;
    }

    /// The generalized strains at the parent coordinate xi in terms of the global dofs
    BSized strainOperator( double xi ) const
    {
      const double s                                 = 0.5 * ( xi + 1 );
      const double L                                 = length;
      const auto [N, dNds]                           = lagrange( s );
      const Eigen::Matrix< double, 1, nHermite > d2H = hermite( s, 2 );

      BSized B = BSized::Zero();
      for ( int a = 0; a < nNodes; a++ ) {
        const int    i  = a * nDofPerNode;
        const double dN = dNds( a ) / L;                                       // d/dx
        const double dv = d2H( 2 * a ) / ( L * L ), dt = d2H( 2 * a + 1 ) / L; // d2/dx2 of the value and slope parts
        B( 0, i ) = dN;
        if constexpr ( nDim == 2 ) {
          B( 1, i + 1 ) = dv, B( 1, i + 2 ) = dt; // kappa = v''
        }
        else {
          B( 1, i + 2 ) = -dv, B( 1, i + 4 ) = dt; // kappa_y = -w''
          B( 2, i + 1 ) = dv, B( 2, i + 5 ) = dt;  // kappa_z = v''
          B( 3, i + 3 ) = dN;                      // chi = phi'
        }
      }
      return B * globalToLocalDofs;
    }

    void initializeYourself() override
    {
      if ( elementProperties.size() == 0 )
        throw std::logic_error( Marmot::Utilities::MakeString()
                                << __PRETTY_FUNCTION__ << ": element " << elLabel
                                << ": assign the element properties before initializing" );
      const VectorDim axis = coordinates.col( 1 ) - coordinates.col( 0 );
      length               = axis.norm();
      if ( length <= 0 )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": element " << elLabel << " has zero length" );
      const VectorDim e1 = axis / length;
      if constexpr ( nNodes == 3 ) {
        // the Hermite and Lagrange functions assume the mid node at s = 1/2 of a straight beam; 1e-6 L accepts the
        // round-off of meshed coordinates and rejects real offsets
        if ( ( coordinates.col( 2 ) - 0.5 * ( coordinates.col( 0 ) + coordinates.col( 1 ) ) ).norm() > 1e-6 * length )
          throw std::invalid_argument( Marmot::Utilities::MakeString()
                                       << __PRETTY_FUNCTION__ << ": element " << elLabel
                                       << ": the mid node must lie at the middle of the beam" );
      }
      if constexpr ( nDim == 2 ) {
        R.row( 0 ) = e1.transpose();
        R.row( 1 ) << -e1( 1 ), e1( 0 );
      }
      else {
        const Eigen::Vector3d v  = elementProperties.template segment< 3 >( 0 );
        const Eigen::Vector3d vn = v - v.dot( e1 ) * e1;
        // a vector (nearly) parallel to the axis defines no e2: its normal part is then round-off
        if ( v.norm() == 0 || vn.norm() < 1e-8 * v.norm() )
          throw std::invalid_argument( Marmot::Utilities::MakeString()
                                       << __PRETTY_FUNCTION__ << ": element " << elLabel
                                       << ": the orientation vector must not be parallel to the axis" );
        const Eigen::Vector3d e2 = vn.normalized();
        R.row( 0 )               = e1.transpose();
        R.row( 1 )               = e2.transpose();
        R.row( 2 )               = e1.cross( e2 ).transpose();
      }

      globalToLocalDofs.setZero();
      for ( int a = 0; a < nNodes; a++ ) {
        globalToLocalDofs.template block< nDim, nDim >( a * nDofPerNode, a * nDofPerNode ) = R;
        if constexpr ( nDim == 2 )
          globalToLocalDofs( a * nDofPerNode + 2, a * nDofPerNode + 2 ) = 1;
        else
          globalToLocalDofs.template block< 3, 3 >( a * nDofPerNode + 3, a * nDofPerNode + 3 ) = R;
      }

      for ( auto& qp : qps ) {
        qp.B  = strainOperator( qp.xi );
        qp.dV = 0.5 * length * qp.weight;
      }
      setCharacteristicLength();
    }

    void setInitialConditions( StateTypes state, const double* ) override
    {
      switch ( state ) {
      case Marmot::Discretizations::Elements::Element::MarmotMaterialInitialization: {
        for ( auto& qp : qps )
          qp.section.initializeStateVars( qp.state->sectionState );
        break;
      }
      default:
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": invalid initial condition" );
      }
    }

    void computeKernels( const double* QTotal_, const double* dQ_, double* Pe_, double* Ke_, double time, double dT )
      override
    {
      Eigen::Map< const RhsSized > QTotal( QTotal_ );
      Eigen::Map< const RhsSized > dQ( dQ_ );
      Eigen::Map< RhsSized >       Pe( Pe_ );
      Eigen::Map< KSized >         Ke( Ke_ );

      for ( auto& qp : qps ) {
        VectorGen sectionForces;
        MatrixGen dSectionForces_dSectionStrains;
        double    energy, dissipation;
        qp.section.computeSection( qp.state->sectionState,
                                   sectionForces,
                                   dSectionForces_dSectionStrains,
                                   energy,
                                   dissipation,
                                   qp.B * dQ,
                                   time,
                                   dT );

        qp.state->sectionForces  = sectionForces;
        qp.state->sectionStrains = qp.B * QTotal;
        qp.state->elasticEnergy  = energy * qp.dV;
        qp.state->dissipation    = dissipation * qp.dV;

        Pe += qp.B.transpose() * sectionForces * qp.dV;
        Ke += qp.B.transpose() * dSectionForces_dSectionStrains * qp.B * qp.dV;
      }
    }

    void computeKernelsExplicit( const double* QTotal, const double* dQ, double* Pe, double time, double dT ) override
    {
      KSized K = KSized::Zero();
      computeKernels( QTotal, dQ, Pe, K.data(), time, dT );
    }

    void computeDistributedLoad( DistributedLoadTypes,
                                 double*,
                                 double*,
                                 int,
                                 const double*,
                                 const double*,
                                 double,
                                 double ) override
    {
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": distributed loads are not supported by beam elements" );
    }

    /// Consistent nodal forces and moments of a body force (per volume), i.e., a line load b A along the axis
    void computeBodyForce( double* P_, double*, const double* load, const double*, double, double ) override
    {
      Eigen::Map< RhsSized >        P( P_ );
      Eigen::Map< const VectorDim > b( load );
      // the body force acts at the section points: a line load q = b A on the axis and, for a section whose centroid
      // (y_c, z_c) is off the axis, the line moment m = r_c x q of the eccentric resultant
      const auto                             c = qps[0].section.integrals();
      const VectorDim                        q = R * b * c[0]; // local line load
      Eigen::Matrix< double, nRotations, 1 > m;
      if constexpr ( nDim == 2 )
        m( 0 ) = -c[1] / c[0] * q( 0 ); // (y_c e2) x q, z component
      else {
        const Eigen::Vector3d rc( 0., c[1] / c[0], c[2] / c[0] );
        m = rc.cross( Eigen::Vector3d( q ) );
      }
      for ( const auto& qp : qps )
        P += ( displacementInterpolation( qp.xi ).transpose() * q + rotationInterpolation( qp.xi ).transpose() * m ) *
             qp.dV;
    }

    void computeInternalEnergy( double& internalEnergy ) override
    {
      internalEnergy = 0.0;
      for ( const auto& qp : qps )
        internalEnergy += qp.state->elasticEnergy;
    }

  protected:
    Marmot::Utilities::StateView getStateViewAtQuadraturePoint( const std::string& stateName, int qpNumber ) override
    {
      const auto& qp = qps[qpNumber];
      if ( stateName == "section forces" )
        return { qp.state->sectionForces.data(), nGeneralized };
      if ( stateName == "section strains" )
        return { qp.state->sectionStrains.data(), nGeneralized };
      if ( qp.state->contains( stateName ) )
        return qp.state->getStateView( stateName );
      // "fiber <k> <state>"
      if ( stateName.rfind( "fiber ", 0 ) == 0 ) {
        const size_t space = stateName.find( ' ', 6 );
        if ( space != std::string::npos )
          return qp.section.getFiberStateView( qp.state->sectionState,
                                               std::stoul( stateName.substr( 6, space - 6 ) ),
                                               stateName.substr( space + 1 ) );
      }
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": unknown state " << stateName );
    }

  public:
    std::vector< double > getCoordinatesAtCenter() override
    {
      const VectorDim x = 0.5 * ( coordinates.col( 0 ) + coordinates.col( 1 ) );
      return std::vector< double >( x.data(), x.data() + nDim );
    }

    std::vector< std::vector< double > > getCoordinatesAtQuadraturePoints() override
    {
      std::vector< std::vector< double > > result;
      for ( const auto& qp : qps ) {
        const double    s = 0.5 * ( qp.xi + 1 );
        const VectorDim x = ( 1 - s ) * coordinates.col( 0 ) + s * coordinates.col( 1 );
        result.emplace_back( x.data(), x.data() + nDim );
      }
      return result;
    }

    int getNumberOfQuadraturePoints() override { return static_cast< int >( qps.size() ); }
  };

} // namespace Marmot::Discretizations::Elements
