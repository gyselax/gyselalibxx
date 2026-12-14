
# Class Hierarchy

This inheritance list is sorted roughly, but not completely, alphabetically:


* **class** [**AdvectionFieldFinder**](classAdvectionFieldFinder.md) _Solve the Poisson-like equation and return the electric field for the coupled Vlasov equation._ 
* **class** [**BarycentricToCartesian**](classBarycentricToCartesian.md) _A class to convert barycentric coordinates to Cartesian coordinates on a triangle._ 
* **class** [**BslAdvection1D**](classBslAdvection1D.md) _A class which computes the advection along the dimension of interest GridInterest._ 
* **class** [**BslAdvectionPolar**](classBslAdvectionPolar.md) _Define an advection operator on 2D_ \((r, \theta)\) _domain._
* **class** [**IAdvectionSpatial**](classIAdvectionSpatial.md) _A class which provides an advection operator._ 
* **class** [**IAdvectionVelocity**](classIAdvectionVelocity.md) _A class which provides an advection operator._ 
* **class** [**ITimeSolverRTheta**](classITimeSolverRTheta.md) _Base class for the time solvers._     
    * **class** [**BslExplicitPredCorrRTheta**](classBslExplicitPredCorrRTheta.md) _A second order explicit predictor-corrector for the Vlasov-Poisson equations._ 
    * **class** [**BslImplicitPredCorrRTheta**](classBslImplicitPredCorrRTheta.md) _A second order implicit predictor-corrector for the Vlasov-Poisson equations._ 
    * **class** [**BslPredCorrRTheta**](classBslPredCorrRTheta.md) _Predictor-corrector for the Vlasov-Poisson equations._ 
* **class** [**IEquilibrium**](classIEquilibrium.md) _An abstract class for initialising a distribution function in (species,vpar,mu)._     
    * **class** [**BumpontailEquilibrium**](classBumpontailEquilibrium.md) _A class that initialises the distribution function as a sum of two Maxwellian functions._ 
    * **class** [**MaxwellianEquilibrium**](classMaxwellianEquilibrium.md) _Equilibrium operator as Maxwellian. This initialises all species._ 
    * **class** [**MaxwellianEquilibrium**](classMaxwellianEquilibrium.md) _Equilibrium operator as Maxwellian. This initialises all species._ 
    * **class** [**MaxwellianEquilibrium**](classMaxwellianEquilibrium.md) _Equilibrium operator as Maxwellian. This initialises all species._ 
* **class** [**CartesianLeviCivitaTensor**](classCartesianLeviCivitaTensor.md) 
* **class** [**CartesianToBarycentric**](classCartesianToBarycentric.md) _A class to convert Cartesian coordinates to barycentric coordinates on a triangle._ 
* **class** [**CartesianToCircular**](classCartesianToCircular.md) _A class for describing the circular 2D mapping._ 
* **class** [**CartesianToCylindrical**](classCartesianToCylindrical.md) _A class for describing the cylindrical 3D mapping._ 
* **class** [**CartesianToCzarny**](classCartesianToCzarny.md) _A class for describing the Czarny 2D mapping._ 
* **class** [**IPartialDerivative**](classIPartialDerivative.md) _An abstract class for a partial derivative operator._     
    * **class** [**INonAnalyticalPartialDerivative**](classINonAnalyticalPartialDerivative.md) _An abstract class for a non-analytical partial derivative operator. This class inherits from_ [_**IPartialDerivative**_](classIPartialDerivative.md) _but adds IdxRange information which is useful when iterating over the dimension along which the derivative is defined. This information may not be relevant for an analytical_[_**IPartialDerivative**_](classIPartialDerivative.md) _as in this case no IdxRange iteration is required._    
        * **class** [**CentralFDMPartialDerivative**](classCentralFDMPartialDerivative.md) _A class which implements a partial derivative operator using a finite differences calculation of order two. A decentered scheme is used at the boundary, whereas centred finite difference are used inside the domain._ 
        * **class** [**CentralFDMPartialDerivativeWithBValue**](classCentralFDMPartialDerivativeWithBValue.md) _A class which implements a partial derivative operator using a finite differences calculation of order two. A decentered scheme is used at the boundary, whereas centred finite difference are used inside the domain._ 
    * **class** [**ConstantPartialDerivative**](classConstantPartialDerivative.md) _A class to get the derivative of a constant function. When the derivative of a function is known to be 0 but the dimension is still needed this class can be used to avoid unnecessary calculations._ 
    * **class** [**INonAnalyticalPartialDerivative**](classINonAnalyticalPartialDerivative.md) _An abstract class for a non-analytical partial derivative operator. This class inherits from_ [_**IPartialDerivative**_](classIPartialDerivative.md) _but adds IdxRange information which is useful when iterating over the dimension along which the derivative is defined. This information may not be relevant for an analytical_[_**IPartialDerivative**_](classIPartialDerivative.md) _as in this case no IdxRange iteration is required._    
        * **class** [**CentralFDMPartialDerivative**](classCentralFDMPartialDerivative.md) _A class which implements a partial derivative operator using a finite differences calculation of order two. A decentered scheme is used at the boundary, whereas centred finite difference are used inside the domain._ 
        * **class** [**CentralFDMPartialDerivativeWithBValue**](classCentralFDMPartialDerivativeWithBValue.md) _A class which implements a partial derivative operator using a finite differences calculation of order two. A decentered scheme is used at the boundary, whereas centred finite difference are used inside the domain._ 
* **class** [**IPartialDerivativeCreator**](classIPartialDerivativeCreator.md) _An abstract class which provides a create\_instance function to instantiate an object of the_ [_**IPartialDerivative**_](classIPartialDerivative.md) _class where required._    
    * **class** [**CentralFDMPartialDerivativeCreator**](classCentralFDMPartialDerivativeCreator.md) _A class which stores information necessary to create a pointer to an instance of the_ [_**CentralFDMPartialDerivative**_](classCentralFDMPartialDerivative.md) _class._
    * **class** [**CentralFDMPartialDerivativeWithBValueCreator**](classCentralFDMPartialDerivativeWithBValueCreator.md) _A class which stores information necessary to create a pointer to an instance of the_ [_**CentralFDMPartialDerivativeWithBValue**_](classCentralFDMPartialDerivativeWithBValue.md) _class._
    * **class** [**ConstantPartialDerivativeCreator**](classConstantPartialDerivativeCreator.md) _A class to create a_ [_**ConstantPartialDerivative**_](classConstantPartialDerivative.md) _via a create\_instance function._
* **class** [**IChargeDensityCalculator**](classIChargeDensityCalculator.md) _A class which computes charges density._     
    * **class** [**ChargeDensityCalculator**](classChargeDensityCalculator.md) _A class which computes charges density with Kokkos._ 
    * **class** [**ChargeDensityCalculator**](classChargeDensityCalculator.md) _A class which computes charges density with Kokkos._ 
    * **class** [**MpiChargeDensityCalculator**](classMpiChargeDensityCalculator.md) _A class which computes charges density with Kokkos._ 
* **class** [**CircularToCartesian**](classCircularToCartesian.md) _A class for describing the circular 2D mapping._ 
* **class** [**CollisionConfigurationSpV2D**](classCollisionConfigurationSpV2D.md) _Class to collect information to initialise the collision operator for a SpVparMu geometry._ 
* **class** [**CollisionOperator**](classCollisionOperator.md) _A class which computes the collision operator in (Sp,vpar,mu)._ 
* **class** [**IRightHandSide**](classIRightHandSide.md) _An abstract class representing a source in Boltzmann equation._     
    * **class** [**CollisionsInter**](classCollisionsInter.md) _Class describing the inter-species collision operator._ 
    * **class** [**CollisionsIntra**](classCollisionsIntra.md) _Class describing the intra-species collision operator._ 
    * **class** [**KineticSource**](classKineticSource.md) _A class that describes a source of particles._ 
    * **class** [**KrookSourceAdaptive**](classKrookSourceAdaptive.md) _A class that describes a source of particles._ 
    * **class** [**KrookSourceConstant**](classKrookSourceConstant.md) _A class that describes a source of particles._ 
* **class** [**CombinedMapping**](classCombinedMapping.md) _A class which describes a mapping which is constructed by combining two mappings. Let us denote Mapping1 as_ \(\mathcal{F}\) _and Mapping2 as_\(\mathcal{G}\) _then this mapping represents:_\(\mathcal{F} \circ \mathcal{G}\) _._
* **class** [**ConstantIdentityInterpolationExtrapolationRule**](classConstantIdentityInterpolationExtrapolationRule.md) _A constant extrapolation rule for identity-based (Lagrange) interpolation._ 
* **class** [**CrankNicolson**](classCrankNicolson.md) _A class which provides an implementation of a Crank-Nicolson method._ 
* **class** [**ITimeStepper**](classITimeStepper.md) _The superclass from which all timestepping methods inherit._ 
* **class** [**CrankNicolsonBuilder**](classCrankNicolsonBuilder.md) _A class to indicate that a Crank-Nicolson time stepper should be constructed for use in other operators._ 
* **class** [**Curl**](classCurl.md) _A class which implements a curl operator The implemented equation is:_ \(\nabla \cross \mathbf{F}\) __\(\nabla \cross \mathbf{F} = {\cal J}_{\rm x}^{-1}\epsilon^{klm}\partial_{x^l} F_m\) _with_\({\cal J}_{\rm x}\) _the jacobian of the system,_\(F_m\) _the covariant components of F and_\(\epsilon^{klm}\) _the Levi-Civita symbol._
* **class** [**CylindricalToCartesian**](classCylindricalToCartesian.md) _A class for describing the cylindrical 3D mapping._ 
* **class** [**CzarnyToCartesian**](classCzarnyToCartesian.md) _A class for describing the Czarny 2D mapping._ 
* **class** [**DerivField**](classDerivField.md) 
* **class** [**DerivFieldCommon**](classDerivFieldCommon.md) 
* **class** [**DerivFieldCommon&lt; FieldType, IdxRange&lt; DDims... &gt; &gt;**](classDerivFieldCommon_3_01FieldType_00_01IdxRange_3_01DDims_8_8_8_01_4_01_4.md) _An abstract class which holds a chunk of memory describing a field and its derivatives. This is the superclass for_ [_**DerivFieldMem**_](classDerivFieldMem.md) _and_[_**DerivField**_](classDerivField.md) _._
* **class** [**DerivFieldMem**](classDerivFieldMem.md) 
* **class** [**DerivReconstructionCoeffs**](classDerivReconstructionCoeffs.md) _Compute the coefficients a, b and c of the interface derivative reconstruction method._ 
* **class** [**DerivativeCalculatorCommon**](classDerivativeCalculatorCommon.md) _Abstract class to hold the interface derivative coefficients and the index ranges. This is the superclass for interface derivative calculators defined in this folder._     
    * **class** [**InterfacesDerivativeCalculator**](classInterfacesDerivativeCalculator.md) _Class to compute the interface derivatives along a given direction on all the interfaces with an approximation formula._ 
    * **class** [**InterfacesExactDerivativeCalculator**](classInterfacesExactDerivativeCalculator.md) _Class to compute the interface derivatives along a given direction on all the interfaces._ 
* **class** [**DiocotronDensitySolution**](classDiocotronDensitySolution.md) _The diocotron exact solution of the density_ \(\rho\) _._
* **class** [**DiscreteMapping**](classDiscreteMapping.md) _A mapping whose values are only known at the mesh points of a grid, evaluated elsewhere using an interpolating function._ 
* **class** [**DiscretePoloidalCSSplineMapping**](classDiscretePoloidalCSSplineMapping.md) _A class for describing discrete 2D mappings from the logical domain to the physical domain._ 
* **class** [**DiscretePoloidalCSSplineMappingBuilder**](classDiscretePoloidalCSSplineMappingBuilder.md) _A class to create a_ [_**DiscretePoloidalCSSplineMapping**_](classDiscretePoloidalCSSplineMapping.md) _instance from an analytical mapping. This class creates and stores splines memory spaces describing the analytical mapping. The discrete mapping is then created using the splines without copying data._
* **class** [**EdgeTransformation**](classEdgeTransformation.md) _Transform a coordinate or an index from one edge to the one on the other edge._ 
* **class** [**ElementwiseSplinePolarFootFinder**](classElementwiseSplinePolarFootFinder.md) _A device-callable functor that finds the foot of the characteristic at a single grid point in polar coordinates using spline interpolation._ 
* **class** [**ElementwiseSplinePolarFootFinderMem**](classElementwiseSplinePolarFootFinderMem.md) _The owning counterpart to_ [_**ElementwiseSplinePolarFootFinder**_](classElementwiseSplinePolarFootFinder.md) _._
* **class** [**Euler**](classEuler.md) _A class which provides an implementation of an explicit_ [_**Euler**_](classEuler.md) _method._
* **class** [**ExplicitTimeStepperBuilder**](classExplicitTimeStepperBuilder.md) _A class to indicate that an explicit time stepper should be constructed for use in other operators._ 
* **class** [**IPoissonSolver**](classIPoissonSolver.md)     
    * **class** [**FEM1DPoissonSolver**](classFEM1DPoissonSolver.md) 
* **class** [**FFTPoissonSolver**](classFFTPoissonSolver.md) 
* **class** [**FluidMoments**](classFluidMoments.md) _A class that computes fluid moments of the distribution function._ 
* **class** [**IPolarPoissonLikeSolver**](classIPolarPoissonLikeSolver.md)     
    * **class** [**PolarSplineFEMPoissonLikeSolver**](classPolarSplineFEMPoissonLikeSolver.md) _Define a polar PDE solver for a Poisson-like equation._ 
* **class** [**GMGPolarTools::HomogeneousDirichletBoundaryConditions**](classGMGPolarTools_1_1HomogeneousDirichletBoundaryConditions.md) _Homogeneous Dirichlet boundary conditions satisfying the GMGPolar BoundaryConditions concept._ 
* **class** [**GMGPolarTools::MappingToDomainGeometry**](classGMGPolarTools_1_1MappingToDomainGeometry.md) _Wraps a gyselalibxx coordinate mapping to satisfy the GMGPolar DomainGeometry concept._ 
* **class** [**GMGPolarTools::PolarPoissonLikeCoefficients**](classGMGPolarTools_1_1PolarPoissonLikeCoefficients.md) _Wraps gyselalibxx interpolation-represented coefficients to satisfy the GMGPolar DensityProfileCoefficients concept._ 
* **class** [**GaussLegendre**](classGaussLegendre.md) _An operator for constructing a Gauss-Legendre quadrature._ 
* **class** [**GeometryVxVyXY**](classGeometryVxVyXY.md) _A class providing aliases for useful subindex ranges of the geometry when the data is saved with the velocity dimensions distributed across MPI ranks. It is used as template parameter for generic dimensionality-agnostic operators such as advections._ 
* **class** [**GeometryXVx**](classGeometryXVx.md) _A class providing aliases for useful subindex ranges of the geometry. It is used as template parameter for generic dimensionality-agnostic operators such as advections._ 
* **class** [**GeometryXYVxVy**](classGeometryXYVxVy.md) _A class providing aliases for useful subindex ranges of the geometry when the data is saved with the spatial dimensions distributed across MPI ranks. It is used as template parameter for generic dimensionality-agnostic operators such as advections._ 
* **class** [**Gradient**](classGradient.md) _A class which implements a gradient operator._ 
* **class** [**GradientCreator**](classGradientCreator.md) _Operator to calculate the gradient of a function._ 
* **class** [**GyroAverageOperator**](classGyroAverageOperator.md) _Operator to compute the gyroaverage of a field as a weighted sum of the its value at pre- determined sample points along the gyro-motion._ 
* **class** [**IBoltzmannSolver**](classIBoltzmannSolver.md) _An abstract class for solving a Boltzmann equation._     
    * **class** [**SplitRightHandSideSolver**](classSplitRightHandSideSolver.md) _A class that solves a Boltzmann equation using Strang's splitting._ 
    * **class** [**SplitVlasovSolver**](classSplitVlasovSolver.md) _A class that solves a Vlasov equation using Strang's splitting._ 
* **class** [**IInitialisation**](classIInitialisation.md) _An abstract class that allows for initialising a distribution function._     
    * **class** [**NoPerturbInitialisation**](classNoPerturbInitialisation.md) _Initialisation operator with no perturbation, i.e the distribution function equal to the Maxwellian._ 
    * **class** [**RestartInitialisation**](classRestartInitialisation.md) _A class that initialises the distribution function from a previous simulation._ 
    * **class** [**SingleModePerturbInitialisation**](classSingleModePerturbInitialisation.md) _A class that initialises the distribution function as a perturbed Maxwellian._ 
    * **class** [**SingleModePerturbInitialisation**](classSingleModePerturbInitialisation.md) _A class that initialises the distribution function as a perturbed Maxwellian._ 
* **class** [**IMPILayout**](classIMPILayout.md) _A super class describing a way in which data may be laid out across MPI processes._     
    * **class** [**MPILayout**](classMPILayout.md) _A class describing a way in which data may be laid out across MPI processes._ 
    * **class** [**MPILayout**](classMPILayout.md) _A class describing a way in which data may be laid out across MPI processes._ 
* **class** [**IMPITranspose**](classIMPITranspose.md) _A superclass describing an operator for converting from/to different MPI layouts._     
    * **class** [**MPITransposeAllToAll**](classMPITransposeAllToAll.md) _A class describing an operator for converting from/to different MPI layouts using AlltoAll._ 
* **class** [**IPoissonSolver&lt; IdxRange&lt; ODims... &gt;, IdxRangeFull, DataType, MemorySpace, LayoutSpace &gt;**](classIPoissonSolver_3_01IdxRange_3_01ODims_8_8_8_01_4_00_01IdxRangeFull_00_01DataType_00_01MemorySpace_00_01LayoutSpace_01_4.md) 
* **class** [**IPolarPoissonLikeSolver&lt; IdxRange&lt; ODims... &gt;, IdxRangeFull, MemorySpace, LayoutSpace &gt;**](classIPolarPoissonLikeSolver_3_01IdxRange_3_01ODims_8_8_8_01_4_00_01IdxRangeFull_00_01MemorySpace_00_01LayoutSpace_01_4.md) 
* **class** [**IQNSolver**](classIQNSolver.md) _Base class for a Quasi-Neutrality solver._     
    * **class** [**NullQNSolver**](classNullQNSolver.md) _Null operator._ 
    * **class** [**NullQNSolver**](classNullQNSolver.md) _Null operator._ 
    * **class** [**QNSolver**](classQNSolver.md) _An operator which solves the Quasi-Neutrality equation using a fast Fourier transform._ 
    * **class** [**QNSolver**](classQNSolver.md) _An operator which solves the Quasi-Neutrality equation using a fast Fourier transform._ 
* **class** [**ITimeSolver**](classITimeSolver.md) _An abstract class for solving a Boltzmann-Poisson system of equations._     
    * **class** [**PredCorr**](classPredCorr.md) _A class that solves a Boltzmann-Poisson system of equations using a predictor-corrector scheme._ 
    * **class** [**PredCorr**](classPredCorr.md) _A class that solves a Boltzmann-Poisson system of equations using a predictor-corrector scheme._ 
* **class** [**IVlasovSolver**](classIVlasovSolver.md) _An abstract class for solving a Vlasov equation._     
    * **class** [**MpiSplitVlasovSolver**](classMpiSplitVlasovSolver.md) _A class that solves a Vlasov equation using Strang's splitting on an MPI distributed mesh._ 
    * **class** [**SplitVlasovSolver**](classSplitVlasovSolver.md) _A class that solves a Vlasov equation using Strang's splitting._ 
* **class** [**IdentityCoordinateChange**](classIdentityCoordinateChange.md) _A class describing an identity transformation._ 
* **class** [**IdentityInterpolationBuilder**](classIdentityInterpolationBuilder.md) _A builder class for copying data._ 
* **class** [**IdentityTensor**](classIdentityTensor.md) 
* **class** [**IdxRuntimePatch**](classIdxRuntimePatch.md) 
* **class** [**InterpolationBuilder2DCollection**](classInterpolationBuilder2DCollection.md) _A class to call all the builders of all the patches once._ 
* **class** [**InterpolationBuilder2DCollection&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; Builders... &gt; &gt;**](classInterpolationBuilder2DCollection_3_01ddc_1_1TypeSeq_3_01Patches_8_8_8_01_4_00_01ddc_1_1Type8e3f4e34d093a5390cc74d679af413db.md) _A class to call all the builders of all the patches once._ 
* **class** [**InterpolationBuilderCollection**](classInterpolationBuilderCollection.md) _A class to call all the builders of all the patches once._ 
* **class** [**InterpolationBuilderCollection&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; Builders... &gt; &gt;**](classInterpolationBuilderCollection_3_01ddc_1_1TypeSeq_3_01Patches_8_8_8_01_4_00_01ddc_1_1TypeSeq_3_01Builders_8_8_8_01_4_01_4.md) _A class to call all the builders of all the patches once._ 
* **class** [**InterpolationEvaluator2DCollection**](classInterpolationEvaluator2DCollection.md) _A class to evaluate all the interpolations of all the patches at once._ 
* **class** [**InterpolationEvaluator2DCollection&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; Evaluators... &gt;, PatchLocator, ExtrapolationRule &gt;**](classInterpolationEvaluator2DCollection_3_01ddc_1_1TypeSeq_3_01Patches_8_8_8_01_4_00_01ddc_1_1Tyd0245b5be4db6de549c4015b188c4106.md) _A class to evaluate all the interpolations of all the patches at once._ 
* **class** [**InvJacobianOPoint**](classInvJacobianOPoint.md) _An operator for calculating the inverse of the Jacobian at an O-point. This class is used in_ [_**CombinedMapping**_](classCombinedMapping.md) _to calculate the inverse of the Jacobian at an O-point when one of the mappings does not allow the evaluation of its Jacobian/inverse Jacobian at the O-point._
* **class** [**InvJacobianOPoint&lt; CombinedMapping&lt; CircularToCartesian&lt; R, Theta, X, Y &gt;, CartesianToCircular&lt; Xpc, Ypc, R, Theta &gt;, Coord&lt; R, Theta &gt; &gt;, Coord&lt; R, Theta &gt; &gt;**](classInvJacobianOPoint_3_01CombinedMapping_3_01CircularToCartesian_3_01R_00_01Theta_00_01X_00_011f0856ff18a48089a53c5f1911a7657f.md) 
* **class** [**InvJacobianOPoint&lt; CombinedMapping&lt; CzarnyToCartesian&lt; R, Theta, X, Y &gt;, CartesianToCircular&lt; Xpc, Ypc, R, Theta &gt;, Coord&lt; R, Theta &gt; &gt;, Coord&lt; R, Theta &gt; &gt;**](classInvJacobianOPoint_3_01CombinedMapping_3_01CzarnyToCartesian_3_01R_00_01Theta_00_01X_00_01Y_f284f6a7d72ad542b1021d394c9404b9.md) 
* **class** [**InvJacobianOPoint&lt; CombinedMapping&lt; DiscretePoloidalCSSplineMapping&lt; X, Y, SplineEvaluator, R, Theta, MemorySpace &gt;, CartesianToCircular&lt; Xpc, Ypc, R, Theta &gt;, Coord&lt; R, Theta &gt; &gt;, Coord&lt; R, Theta &gt; &gt;**](classInvJacobianOPoint_3_01CombinedMapping_3_01DiscretePoloidalCSSplineMapping_3_01X_00_01Y_00_0094100a2a6124b5e8871c4c2d8bff0e7.md) 
* **class** [**InverseJacobianMatrix**](classInverseJacobianMatrix.md) 
* **class** [**KelvinHelmholtzInstabilityInitialisation**](classKelvinHelmholtzInstabilityInitialisation.md) _Initialise the allfdistribu function._ 
* **class** [**LagrangeEvaluator**](classLagrangeEvaluator.md) _A class to evaluate, differentiate or integrate a Lagrange function._ 
* **class** [**LeviCivitaTensor**](classLeviCivitaTensor.md) 
* **class** [**LiePoissonBracket**](classLiePoissonBracket.md) _A class which implements a gyrokinetic Poisson bracket operator. The implemented equation is:_ \(\{F, G\} = b\dot(\nabla F \cross \nabla G)\) _with_\(b= \mathbf{B} / B\) _the unitary magnetic field, i.e:_\(\{F, G\} = {\cal J}_{\rm x}^{-1}\epsilon^{ijk}\partial_{x^i} F \partial_{x^j} G b_k\) _with_\({\cal J}_{\rm x}\) _the jacobian of the system,_\(b_k\) _the covariant components of b and_\(\epsilon^{ijk}\) _the Levi-Civita symbol._
* **class** [**LinearCoordTransform**](classLinearCoordTransform.md) _A class describing a linear coordinate transformation._ 
* **class** [**MatchingIdxSlice**](classMatchingIdxSlice.md) _Store the conforming indexes of each patch of a given interface._ 
* **class** [**Matrix**](classMatrix.md) _The super class from which matrix classes should inherit. This class is used to solve matrix equations._     
    * **class** [**Matrix\_Banded**](classMatrix__Banded.md) _A matrix class representing a banded matrix._ 
    * **class** [**Matrix\_Corner\_Block**](classMatrix__Corner__Block.md) _A class representing a matrix with the following block pattern:_     
        * **class** [**Matrix\_Centre\_Block**](classMatrix__Centre__Block.md) _A_ [_**Matrix**_](classMatrix.md) _representing a matrix which has a banded region. This matrix must be able to be described by the following block matrices:_
        * **class** [**Matrix\_Periodic\_Banded**](classMatrix__Periodic__Banded.md) _A class representing a periodic banded matrix. A periodic banded matrix is like a banded matrix but additionally contains non- zero values in the corners. I.e it has the following sparsity pattern:_ 
    * **class** [**Matrix\_Dense**](classMatrix__Dense.md) _A class describing a dense matrix._ 
    * **class** [**Matrix\_PDS\_Tridiag**](classMatrix__PDS__Tridiag.md) _A class representing a real symmetric positive definite matrix._ 
* **class** [**MatrixBatch**](classMatrixBatch.md) [_**MatrixBatch**_](classMatrixBatch.md) _superclass for managing a collection of linear systems. The main assumption is that all matrices have the same size. It is also assumed that each matrix is used to solve one equation._    
    * **class** [**MatrixBatchCsr**](classMatrixBatchCsr.md) [_**Matrix**_](classMatrix.md) _class which is able to manage and solve a batch of sparse linear systems. Executes on either CPU or GPU. It takes advantage of the sparse structure, and the only batched solver available in Ginkgo : Stabilised Bicg. This class uses the CSR storage format which needs three arrays, one stores values, the other column indices. The third array contains the count of non-zero inside the matrix lines.(eg:for a given line index i nn\_per\_row[i]= sum of non-zeros until line i) The class returns these arrays (as Kokkos views) with the get\_csr\_views function, it is then possible to fill them outside the class. The sparsity pattern is the same for all matrices, hence column indices are stored only for one system. Tolerance and maximal number of iterations, which are parameters for the iterative solver, are set in the constructor. It is possible to get convergence information by activating the logger at constructor call._
    * **class** [**MatrixBatchEll**](classMatrixBatchEll.md) [_**Matrix**_](classMatrix.md) _class which is able to manage and solve a batch of sparse linear systems. Executes on either CPU or GPU. It takes advantage of the sparse structure, and the only batched solver available in Ginkgo : Stabilised Bicg. The sparsity pattern is assumed to be the same for all matrices. ie the non-zero components are located at the same places for all matrices. This class uses the ELL storage format which needs two 1D arrays, one stores values the other column indices. The class returns these arrays (as Kokkos views) with the get\_batch\_idx\_and\_vals function, it is then possible to fill them outside the class. Tolerance and maximal number of iterations, which are parameters for the iterative solver, are set in the constructor. It is possible to get convergence information by activating the logger at constructor call._
    * **class** [**MatrixBatchTridiag**](classMatrixBatchTridiag.md) _A structure for solving a set of independent tridiagonal systems using a direct method. The parallelism operates on the whole collection by dispatching to threads. Each problem is treated sequentially, by the tridiagonal matrix algorithm (TDMA). This solver is stable for tridiagonal matrices which satisfy one of the following conditions:_ 
* **class** [**MetricTensorEvaluator**](classMetricTensorEvaluator.md) _An operator for calculating the metric tensor._ 
* **class** [**Moments::Impl**](classMoments_1_1Impl.md) [_**Impl**_](classMoments_1_1Impl.md) _object storing attributes in_`MemorySpace` _._
* **class** [**MpiScopeGuard**](classMpiScopeGuard.md) _RAII wrapper for MPI initialisation and finalisation._ 
* **class** [**MultipatchConnectivity**](classMultipatchConnectivity.md) _A helper class which provides functionalities to recognise how different patches are connected._ 
* **class** [**NDIdentityInterpolationBuilder**](classNDIdentityInterpolationBuilder.md) _An ND builder that copies function values directly as interpolation coefficients._ 
* **class** [**NDIdentityInterpolationBuilder&lt; ExecSpace, MemorySpace, DataType, IdxRangeInterpolation, IdxRange&lt; Basis... &gt; &gt;**](classNDIdentityInterpolationBuilder_3_01ExecSpace_00_01MemorySpace_00_01DataType_00_01IdxRangeIn4bcac5b3fb4ccc82c859be6708c9c5ff.md) _The implementation of_ [_**NDIdentityInterpolationBuilder**_](classNDIdentityInterpolationBuilder.md) _. This is separate to allow a variadic Basis._
* **class** [**NDLagrangeEvaluator**](classNDLagrangeEvaluator.md) _Evaluates an ND Lagrange polynomial via a tensor product of 1D evaluations._ 
* **class** [**NonUniformLagrangeBasis::Impl**](classNonUniformLagrangeBasis_1_1Impl.md) _Storage class of the static attributes of the discrete dimension._ 
* **class** [**OnionPatchLocator**](classOnionPatchLocator.md) [_**Patch**_](structPatch.md) _locator specialised for "onion" geometry._
* **class** [**OnionPatchLocator&lt; MultipatchType&lt; IdxRangeOnPatch, Patches... &gt;, LogicalToPhysicalMapping, PhysicalToLogicalMapping, ExecSpace &gt;**](classOnionPatchLocator_3_01MultipatchType_3_01IdxRangeOnPatch_00_01Patches_8_8_8_01_4_00_01Logicff6c45b073183ccdfc0de0e4a415a7fa.md) [_**Patch**_](structPatch.md) _locator specialised for "onion" geometry._
* **class** [**OrthogonalCoordTransforms**](classOrthogonalCoordTransforms.md) _A multi-dimensional coordinate transformation which can be decomposed into multiple orthogonal coordinate transformations._ 
* **class** [**PoissonLikeRHSFunction**](classPoissonLikeRHSFunction.md) _Type of right-hand side (rhs) function of the Poisson equation._ 
* **class** [**PolarBSplines::Impl**](classPolarBSplines_1_1Impl.md) 
* **class** [**PolarFootFinder**](classPolarFootFinder.md) _Operator for finding the feet of the characteristics on a polar slice._ 
* **class** [**PolarSplineEvaluator**](classPolarSplineEvaluator.md) _Define an evaluator on polar B-splines._ 
* **class** [**PolarSplineFEMPoissonLikeAssembler**](classPolarSplineFEMPoissonLikeAssembler.md) _An operator to assemble a Poisson-like stiffness matrix using polar B-splines._ 
* **class** [**PolarSplineFEMPoissonLikeSolver::CoeffEvaluator**](classPolarSplineFEMPoissonLikeSolver_1_1CoeffEvaluator.md) _A wrapper that binds an evaluator with its batched coefficient field to present a single callable_ `double operator()(IdxBatch, CoordRTheta)` _._
* **class** [**PredCorrRK2XY**](classPredCorrRK2XY.md) _Predictor-corrector based on_ [_**RK2**_](classRK2.md) _for the guiding-centre model._
* **class** [**Quadrature**](classQuadrature.md) _A class providing an operator for integrating functions defined on known grid points._ 
* **class** [**RK2**](classRK2.md) _A class which provides an implementation of a second-order Runge-Kutta method._ 
* **class** [**RK3**](classRK3.md) _A class which provides an implementation of a third-order Runge-Kutta method._ 
* **class** [**RK4**](classRK4.md) _A class which provides an implementation of a fourth-order Runge-Kutta method._ 
* **class** [**RefinedDiscretePoloidalCSSplineMappingBuilder**](classRefinedDiscretePoloidalCSSplineMappingBuilder.md) _A class to create a_ [_**DiscretePoloidalCSSplineMapping**_](classDiscretePoloidalCSSplineMapping.md) _instance from an analytical mapping. This class creates an instance which uses more refined splines than the provided builder and evaluator. This class creates and stores splines memory spaces describing the analytical mapping. The discrete mapping is then created using the splines without copying data._
* **class** [**SpeciesInformation::Impl**](classSpeciesInformation_1_1Impl.md) [_**Impl**_](classSpeciesInformation_1_1Impl.md) _object storing attributes in_`MemorySpace` _._
* **class** [**SplineBuilder2DCache**](classSplineBuilder2DCache.md) _A class that stores spline builder coefficients and recomputes them when required._ 
* **class** [**SplineBuilderDerivField2D**](classSplineBuilderDerivField2D.md) _[Temporary] Apply a SplineBuilder2D to a_ [_**DerivField**_](classDerivField.md) _._
* **class** [**SplinePolarFootFinder**](classSplinePolarFootFinder.md) _A class to find the foot of the characteristics on the_ \((r,\theta)\) _plane._
* **class** [**TensorCommon**](classTensorCommon.md) _A superclass for_ [_**Tensor**_](classTensor.md) _calculations._[_**Tensor**_](classTensor.md) _classes containing data will inherit from this class. The class_[_**Tensor**_](classTensor.md) _will represent most Tensors but other subclasses may be necessary (e.g. to access a Vector in a_[_**VectorField**_](classVectorField.md) _)._    
    * **class** [**Tensor**](classTensor.md) _A class representing a_ [_**Tensor**_](classTensor.md) _._
    * **class** [**Tensor**](classTensor.md) _A class representing a_ [_**Tensor**_](classTensor.md) _._
    * **class** [**Tensor**](classTensor.md) _A class representing a_ [_**Tensor**_](classTensor.md) _._
* **class** [**TensorProductBSplinePoissonAssembler**](classTensorProductBSplinePoissonAssembler.md) _An operator to assemble a Poisson-like stiffness matrix using tensor product B-splines._ 
* **class** [**ToroidalToCylindrical**](classToroidalToCylindrical.md) _A class describing a coordinate change from a toroidal system of coordinates to a cylindrical system of coordinates. The toroidal coordinates are described by a polar plane_ \((\rho, \theta)\) _and a perpendicular dimension_\(\phi\) _. The cylindrical coordinates are_\((R, Z, \zeta)\) _._\((R, Z)\) _describe a Cartesian slice._\((\rho, \theta)\) _are therefore defined from this slice with a 2D coordinate change operator._\(\zeta\) _is chosen to be equal to_\(-\phi\) _to preserve the orientation of the axes (following the right-hand rule)._
* **class** [**TriangularBernsteinPolynomialBasis::Impl**](classTriangularBernsteinPolynomialBasis_1_1Impl.md) 
* **class** [**UniformLagrangeBasis::Impl**](classUniformLagrangeBasis_1_1Impl.md) _Storage class of the static attributes of the discrete dimension._ 
* **class** [**VectorFieldCommon**](classVectorFieldCommon.md)     
    * **class** [**VectorField**](classVectorField.md) _A class which holds multiple (scalar) fields in order to represent a vector field._ 
    * **class** [**VectorField**](classVectorField.md) _A class which holds multiple (scalar) fields in order to represent a vector field._ 
    * **class** [**VectorField**](classVectorField.md) _A class which holds multiple (scalar) fields in order to represent a vector field._ 
    * **class** [**VectorField**](classVectorField.md) _A class which holds multiple (scalar) fields in order to represent a vector field._ 
    * **class** [**VectorField**](classVectorField.md) _A class which holds multiple (scalar) fields in order to represent a vector field._ 
    * **class** [**VectorField**](classVectorField.md) _A class which holds multiple (scalar) fields in order to represent a vector field._ 
    * **class** [**VectorField**](classVectorField.md) _A class which holds multiple (scalar) fields in order to represent a vector field._ 
    * **class** [**VectorField**](classVectorField.md) _A class which holds multiple (scalar) fields in order to represent a vector field._ 
    * **class** [**VectorFieldMem**](classVectorFieldMem.md) _Pre-declaration of_ [_**VectorFieldMem**_](classVectorFieldMem.md) _._
    * **class** [**VectorFieldMem**](classVectorFieldMem.md) _Pre-declaration of_ [_**VectorFieldMem**_](classVectorFieldMem.md) _._
    * **class** [**VectorFieldMem**](classVectorFieldMem.md) _Pre-declaration of_ [_**VectorFieldMem**_](classVectorFieldMem.md) _._
    * **class** [**VectorFieldMem**](classVectorFieldMem.md) _Pre-declaration of_ [_**VectorFieldMem**_](classVectorFieldMem.md) _._
    * **class** [**VectorFieldMem**](classVectorFieldMem.md) _Pre-declaration of_ [_**VectorFieldMem**_](classVectorFieldMem.md) _._
    * **class** [**VectorFieldMem**](classVectorFieldMem.md) _Pre-declaration of_ [_**VectorFieldMem**_](classVectorFieldMem.md) _._
    * **class** [**VectorFieldMem**](classVectorFieldMem.md) _Pre-declaration of_ [_**VectorFieldMem**_](classVectorFieldMem.md) _._
* **class** [**VectorFieldCommon&lt; FieldType, ddc::TypeSeq&lt; DDims... &gt; &gt;**](classVectorFieldCommon_3_01FieldType_00_01ddc_1_1TypeSeq_3_01DDims_8_8_8_01_4_01_4.md) _A base class containing the functionalities common to_ [_**VectorField**_](classVectorField.md) _and_[_**VectorFieldMem**_](classVectorFieldMem.md) _._
* **class** [**VortexMergerDensitySolution**](classVortexMergerDensitySolution.md) _Initial condition for the vortex merger simulation._ 
* **class** [**VortexMergerEquilibria**](classVortexMergerEquilibria.md) _Equilibrium solution of a Vlasov-Poissson equations system in polar coordinates._ 
* **class** [**ddcHelper::NonUniformInterpolationPoints**](classddcHelper_1_1NonUniformInterpolationPoints.md) _Helper class for the initialisation of the mesh of interpolation points._ 
* **class** [**polar\_foot\_finder\_details::ElementwiseLogicalAdvLogicalFootFinder**](classpolar__foot__finder__details_1_1ElementwiseLogicalAdvLogicalFootFinder.md) _GPU-callable functor that finds characteristic feet for logical-space advection with foot-finding in logical_ \((r, \theta)\) _space._
* **class** [**polar\_foot\_finder\_details::ElementwiseLogicalAdvLogicalFootFinderMem**](classpolar__foot__finder__details_1_1ElementwiseLogicalAdvLogicalFootFinderMem.md) _Owning manager for_ [_**ElementwiseLogicalAdvLogicalFootFinder**_](classpolar__foot__finder__details_1_1ElementwiseLogicalAdvLogicalFootFinder.md) _._
* **class** [**polar\_foot\_finder\_details::ElementwiseLogicalAdvPseudoPhysFootFinder**](classpolar__foot__finder__details_1_1ElementwiseLogicalAdvPseudoPhysFootFinder.md) _GPU-callable functor that finds characteristic feet for logical-space advection with foot-finding in pseudo-physical space._ 
* **class** [**polar\_foot\_finder\_details::ElementwiseLogicalAdvPseudoPhysFootFinderMem**](classpolar__foot__finder__details_1_1ElementwiseLogicalAdvPseudoPhysFootFinderMem.md) _Owning manager for_ [_**ElementwiseLogicalAdvPseudoPhysFootFinder**_](classpolar__foot__finder__details_1_1ElementwiseLogicalAdvPseudoPhysFootFinder.md) _._
* **class** [**polar\_foot\_finder\_details::ElementwisePhysicalAdvPhysicalFootFinder**](classpolar__foot__finder__details_1_1ElementwisePhysicalAdvPhysicalFootFinder.md) _GPU-callable functor that finds characteristic feet for physical-space advection with foot-finding in physical_ \((x, y)\) _space._
* **class** [**polar\_foot\_finder\_details::ElementwisePhysicalAdvPhysicalFootFinderMem**](classpolar__foot__finder__details_1_1ElementwisePhysicalAdvPhysicalFootFinderMem.md) _Owning manager for_ [_**ElementwisePhysicalAdvPhysicalFootFinder**_](classpolar__foot__finder__details_1_1ElementwisePhysicalAdvPhysicalFootFinder.md) _._
* **class** [**polar\_foot\_finder\_details::ElementwisePhysicalAdvPseudoPhysicalFootFinder**](classpolar__foot__finder__details_1_1ElementwisePhysicalAdvPseudoPhysicalFootFinder.md) _GPU-callable functor that finds characteristic feet for physical-space advection with foot-finding in pseudo-physical_ \((X_{pC}, Y_{pC})\) _space._
* **class** [**polar\_foot\_finder\_details::ElementwisePhysicalAdvPseudoPhysicalFootFinderMem**](classpolar__foot__finder__details_1_1ElementwisePhysicalAdvPseudoPhysicalFootFinderMem.md) _Owning manager for_ [_**ElementwisePhysicalAdvPseudoPhysicalFootFinder**_](classpolar__foot__finder__details_1_1ElementwisePhysicalAdvPseudoPhysicalFootFinder.md) _._
* **class** [**tensor\_tools::IndexedTensor**](classtensor__tools_1_1IndexedTensor.md) _A class to capture the description of a tensor indexed at a specific component. This class should not be explicitly declared in user code. It is the output of a call to the index&lt;...&gt; function and is an input to the tensor\_mul function._ 
* **class** [**tensor\_tools::TensorIndexElement**](classtensor__tools_1_1TensorIndexElement.md) _A class describing an index of a tensor. For example for a 2x2 metric tensor on an (x,y) plane the element_ \(g_{xx}\) _would have the index_[_**TensorIndexElement&lt;TensorIndexSetXY, X, X&gt;**_](classtensor__tools_1_1TensorIndexElement.md) _._
* **class** [**tensor\_tools::TensorIndexElement&lt; ddc::TypeSeq&lt; ValidatingVectorIndexSets... &gt;, Dims... &gt;**](classtensor__tools_1_1TensorIndexElement_3_01ddc_1_1TypeSeq_3_01ValidatingVectorIndexSets_8_8_8_01_4_00_01Dims_8_8_8_01_4.md) _A class describing an index of a tensor. See the general_ [_**TensorIndexElement**_](classtensor__tools_1_1TensorIndexElement.md) _template for more details._
* **struct** [**ConstantExtrapolationRuleOnion**](structConstantExtrapolationRuleOnion.md) _Define constant extrapolation rule for onion shape geometries. Struct useful for the_ [_**InterpolationEvaluator2DCollection**_](classInterpolationEvaluator2DCollection.md) _types._
* **struct** [**CoordWithOPoint**](structCoordWithOPoint.md) 
* **struct** [**CoordWithOPoint&lt; Coord&lt; Dim1, Dim2 &gt; &gt;**](structCoordWithOPoint_3_01Coord_3_01Dim1_00_01Dim2_01_4_01_4.md) _A class to identify the radial and poloidal components of a 2D cuvilinear coordinate._ 
* **struct** [**DerivativeCalculatorCommon::DerivCoeffsTypes**](structDerivativeCalculatorCommon_1_1DerivCoeffsTypes.md) 
* **struct** [**DerivativeCalculatorCommon::DerivCoeffsTypes&lt; std::index\_sequence&lt; I... &gt; &gt;**](structDerivativeCalculatorCommon_1_1DerivCoeffsTypes_3_01std_1_1index__sequence_3_01I_8_8_8_01_4_01_4.md) 
* **struct** [**Edge**](structEdge.md) _Define an edge of a given patch._ 
* **struct** [**ExtrapolationRule::Constant**](structExtrapolationRule_1_1Constant.md) _Tag selecting constant extrapolation._ 
* **struct** [**ExtrapolationRule::NullValue**](structExtrapolationRule_1_1NullValue.md) _Tag selecting null extrapolation: the function evaluates to zero outside the domain._ 
* **struct** [**ExtrapolationRule::OneSidedPeriodic**](structExtrapolationRule_1_1OneSidedPeriodic.md) _Tag selecting periodic extrapolation._ 
* **struct** [**FluidMoments::MomentDensity**](structFluidMoments_1_1MomentDensity.md) 
* **struct** [**FluidMoments::MomentTemperature**](structFluidMoments_1_1MomentTemperature.md) 
* **struct** [**FluidMoments::MomentVelocity**](structFluidMoments_1_1MomentVelocity.md) 
* **struct** [**GaussLegendreCoefficients**](structGaussLegendreCoefficients.md) _A structure containing the weights and positions associated with a Gauss-Legendre quadrature using NPoints points._ 
* **struct** [**Interface**](structInterface.md) _Represent a simple interface where two edges intersect._ 
* **struct** [**InterpolationBuilder2DCollection&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; Builders... &gt; &gt;::BindMultipatchIdxRange**](structInterpolationBuilder2DCollection_3_01ddc_1_1TypeSeq_3_01Patches_8_8_8_01_4_00_01ddc_1_1Typ84adf7100b3214865c9cf1181e93b536.md) _A structure to bind a MultipatchType to a per-patch index range transformation._ 
* **struct** [**InterpolationBuilderTraits**](structInterpolationBuilderTraits.md) _A traits struct for accessing type aliases of an interpolation builder._ 
* **struct** [**InterpolationBuilderTraits&lt; InterpolationBuilder2DCollection&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; Builders... &gt; &gt; &gt;**](structInterpolationBuilderTraits_3_01InterpolationBuilder2DCollection_3_01ddc_1_1TypeSeq_3_01Pat07d497f4f95ba72517b2f5c144de3102.md) _Specialisation of_ [_**InterpolationBuilderTraits**_](structInterpolationBuilderTraits.md) _for_[_**InterpolationBuilder2DCollection**_](classInterpolationBuilder2DCollection.md) _._
* **struct** [**InterpolationBuilderTraits&lt; ddc::SplineBuilder2D&lt; ExecSpace, MemorySpace, BSpline1, BSpline2, InterpolationDDim1, InterpolationDDim2, BcLower1, BcUpper1, BcLower2, BcUpper2, Solver &gt; &gt;**](structInterpolationBuilderTraits_3_01ddc_1_1SplineBuilder2D_3_01ExecSpace_00_01MemorySpace_00_01139ee644a269160eaf45f5fb9131cecb.md) _Specialisation of_ [_**InterpolationBuilderTraits**_](structInterpolationBuilderTraits.md) _for ddc::SplineBuilder2D._
* **struct** [**InterpolationBuilderTraits&lt; ddc::SplineBuilder3D&lt; ExecSpace, MemorySpace, BSpline1, BSpline2, BSpline3, InterpolationDDim1, InterpolationDDim2, InterpolationDDim3, BcLower1, BcUpper1, BcLower2, BcUpper2, BcLower3, BcUpper3, Solver &gt; &gt;**](structInterpolationBuilderTraits_3_01ddc_1_1SplineBuilder3D_3_01ExecSpace_00_01MemorySpace_00_014f639d4751dd5d28919213bbbf9871e3.md) _Specialisation of_ [_**InterpolationBuilderTraits**_](structInterpolationBuilderTraits.md) _for ddc::SplineBuilder3D._
* **struct** [**InterpolationBuilderTraits&lt; ddc::SplineBuilder&lt; ExecSpace, MemorySpace, BSplines, InterpolationDDim, SBCLower, SBCUpper, Solver &gt; &gt;**](structInterpolationBuilderTraits_3_01ddc_1_1SplineBuilder_3_01ExecSpace_00_01MemorySpace_00_01BS04e46d553625cfb48b00fa941a11f2b1.md) _Specialisation of_ [_**InterpolationBuilderTraits**_](structInterpolationBuilderTraits.md) _for ddc::SplineBuilder._
* **struct** [**InterpolationEvaluator2DCollection&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; Evaluators... &gt;, PatchLocator, ExtrapolationRule &gt;::GridCoordProvider**](structInterpolationEvaluator2DCollection_3_01ddc_1_1TypeSeq_3_01Patches_8_8_8_01_4_00_01ddc_1_1Tc70659a7308b3bd18c954bafb2537ce4.md) _A tool providing the default coordinates at which the interpolations are evaluated or differentiated: the coordinates of the grid points of the mesh on which the values are defined (ddc::coordinate(idx)). Must be public for functions on GPU._ 
* **struct** [**InterpolationEvaluatorTraits**](structInterpolationEvaluatorTraits.md) _A traits struct for accessing type aliases of an interpolation evaluator._ 
* **struct** [**InterpolationEvaluatorTraits&lt; InterpolationEvaluator2DCollection&lt; ddc::TypeSeq&lt; Patches... &gt;, ddc::TypeSeq&lt; Evaluators... &gt;, PatchLocator, ExtrapolationRule &gt; &gt;**](structInterpolationEvaluatorTraits_3_01InterpolationEvaluator2DCollection_3_01ddc_1_1TypeSeq_3_0c93194e41ee8aa7e40540631da9b9eaa.md) _Specialisation of_ [_**InterpolationEvaluatorTraits**_](structInterpolationEvaluatorTraits.md) _for_[_**InterpolationEvaluator2DCollection**_](classInterpolationEvaluator2DCollection.md) _._
* **struct** [**InterpolationEvaluatorTraits&lt; ddc::SplineEvaluatorND&lt; ExecSpace, MemorySpace, ddc::TypeSeq&lt; BSplines... &gt;, ddc::TypeSeq&lt; EvaluationDDim... &gt;, ddc::TypeSeq&lt; ExtrapolationRule... &gt; &gt; &gt;**](structInterpolationEvaluatorTraits_3_01ddc_1_1SplineEvaluatorND_3_01ExecSpace_00_01MemorySpace_081f66aa0d73363d3d8f1d592f76dbe8f.md) _Specialisation of_ [_**InterpolationEvaluatorTraits**_](structInterpolationEvaluatorTraits.md) _for ddc::SplineEvaluatorND._
* **struct** [**Kokkos::reduction\_identity&lt; Tensor&lt; ElementType, ValidIndexSet... &gt; &gt;**](structKokkos_1_1reduction__identity_3_01Tensor_3_01ElementType_00_01ValidIndexSet_8_8_8_01_4_01_4.md) _A specialisation of Kokkos::reduction\_identity to allow calling parallel\_transform on tensors._ 
* **struct** [**Mu**](structMu.md) _Define non periodic magnetic momentum_ \(\mu\) _._
* **struct** [**NullExtrapolationRule**](structNullExtrapolationRule.md) _Define null extrapolation rule common to all geometries._ 
* **struct** [**OutsideEdge**](structOutsideEdge.md) _Define an edge for the outside index range._ [_**OutsideEdge**_](structOutsideEdge.md) _is a pseudo-edge outside the index range used to define interfaces between patches and the outside index range._
* **struct** [**Patch**](structPatch.md) _Base tag for a patch._ 
* **struct** [**Patch&lt; PatchId, grid1, grid2, bsplines\_dim1, bsplines\_dim2 &gt;**](structPatch_3_01PatchId_00_01grid1_00_01grid2_00_01bsplines__dim1_00_01bsplines__dim2_01_4.md) _Tag for a patch._ 
* **struct** [**PolarBSplines::Impl::Corner1Tag**](structPolarBSplines_1_1Impl_1_1Corner1Tag.md) _The tag for the first corner of the Barycentric coordinates._ 
* **struct** [**PolarBSplines::Impl::Corner2Tag**](structPolarBSplines_1_1Impl_1_1Corner2Tag.md) _The tag for the second corner of the Barycentric coordinates._ 
* **struct** [**PolarBSplines::Impl::Corner3Tag**](structPolarBSplines_1_1Impl_1_1Corner3Tag.md) _The tag for the third corner of the Barycentric coordinates._ 
* **struct** [**R**](structR.md) _Define non periodic real contravariant_ [_**R**_](structR.md) _dimension._
* **struct** [**R\_cov**](structR__cov.md) _Define non periodic real covariant_ [_**R**_](structR.md) _dimension._
* **struct** [**RefinedDiscretePoloidalCSSplineMappingBuilder::Build\_BuilderType**](structRefinedDiscretePoloidalCSSplineMappingBuilder_1_1Build__BuilderType.md) 
* **struct** [**RefinedDiscretePoloidalCSSplineMappingBuilder::Build\_BuilderType&lt; ddc::SplineBuilder2D&lt; ExecSpace, MemorySpace, BSplinesROriginal, BSplinesThetaOriginal, GridROriginal, GridThetaOriginal, SBCLower1, SBCUpper1, SBCLower2, SBCUpper2, Solver &gt; &gt;**](structRefinedDiscretePoloidalCSSplineMappingBuilder_1_1Build__BuilderType_3_01ddc_1_1SplineBuilda5addbecd630ca6ccf69931edf7a6e5a.md) 
* **struct** [**SplineBoundaryClosures**](structSplineBoundaryClosures.md) _Groups the lower (min) and upper (max) ddc::SplineBuilderClosure of a spline builder into a single non-type template argument._ 
* **struct** [**Theta**](structTheta.md) _Define periodic real contravariant_ [_**Theta**_](structTheta.md) _dimension._
* **struct** [**Theta\_cov**](structTheta__cov.md) _Define periodic real covariant_ [_**Theta**_](structTheta.md) _dimension._
* **struct** [**Vpar**](structVpar.md) _Define non periodic parallel velocity_ \(v_\parallel\) _._
* **struct** [**Vr**](structVr.md) _Define non periodic real_ [_**R**_](structR.md) _velocity dimension._
* **struct** [**Vtheta**](structVtheta.md) _Define periodic real_ [_**Theta**_](structTheta.md) _velocity dimension._
* **struct** [**Vx**](structVx.md) _Define non periodic real_ [_**X**_](structX.md) _velocity dimension._
* **struct** [**Vy**](structVy.md) _Define non periodic real_ [_**Y**_](structY.md) _velocity dimension._
* **struct** [**X**](structX.md) _Define non periodic real_ [_**X**_](structX.md) _dimension._
* **struct** [**X\_pC**](structX__pC.md) _Tag the first non periodic dimension in the pseudo physical domain (pseudo-Cartesian coordinates)._ 
* **struct** [**Y**](structY.md) _Define non periodic real_ [_**Y**_](structY.md) _dimension._
* **struct** [**Y\_pC**](structY__pC.md) _Tag the second non periodic dimension in the pseudo physical domain (pseudo-Cartesian coordinates)._ 
* **struct** [**connectivity\_details::AddToTypeSeq**](structconnectivity__details_1_1AddToTypeSeq.md) _A class which helps insert an element into a type sequence._ 
* **struct** [**connectivity\_details::AddToTypeSeq&lt; ToInsert, TypeSeq, BackInsert &gt;**](structconnectivity__details_1_1AddToTypeSeq_3_01ToInsert_00_01TypeSeq_00_01BackInsert_01_4.md) _Specialisation of_ [_**AddToTypeSeq**_](structconnectivity__details_1_1AddToTypeSeq.md) _to add an element at the back of the type sequence._
* **struct** [**connectivity\_details::AddToTypeSeq&lt; ToInsert, TypeSeq, FrontInsert &gt;**](structconnectivity__details_1_1AddToTypeSeq_3_01ToInsert_00_01TypeSeq_00_01FrontInsert_01_4.md) _Specialisation of_ [_**AddToTypeSeq**_](structconnectivity__details_1_1AddToTypeSeq.md) _to add an element at the front of the type sequence._
* **struct** [**connectivity\_details::CollectAllGridsOnDim**](structconnectivity__details_1_1CollectAllGridsOnDim.md) _A class which collects all grids along a given dimension in both directions._ 
* **struct** [**connectivity\_details::CollectAllInterfacesOnDim**](structconnectivity__details_1_1CollectAllInterfacesOnDim.md) _A class which collects all grids along a given dimension in both directions._ 
* **struct** [**connectivity\_details::CollectGridsAlongDim**](structconnectivity__details_1_1CollectGridsAlongDim.md) _A class which collects grids along a given dimension on a specified direction from a starting edge._ 
* **struct** [**connectivity\_details::CollectGridsAlongDim&lt; StartEdge, InterfaceTypeSeq, insert\_pos, FoundGrids, MatchingEdge, false &gt;**](structconnectivity__details_1_1CollectGridsAlongDim_3_01StartEdge_00_01InterfaceTypeSeq_00_01insd7a4bdb826ecb568487bbd509c5f008b.md) _Specialisation of_ [_**CollectGridsAlongDim**_](structconnectivity__details_1_1CollectGridsAlongDim.md) _to iterate recursively over the grids on the dimension._
* **struct** [**connectivity\_details::CollectGridsAlongDim&lt; StartEdge, InterfaceTypeSeq, insert\_pos, FoundGrids, MatchingEdge, true &gt;**](structconnectivity__details_1_1CollectGridsAlongDim_3_01StartEdge_00_01InterfaceTypeSeq_00_01ins8ee738c554d8fbbf6bab92ba87dd3b80.md) _Specialisation of_ [_**CollectGridsAlongDim**_](structconnectivity__details_1_1CollectGridsAlongDim.md) _to stop when the grid has already been identified (due to periodicity)._
* **struct** [**connectivity\_details::CollectGridsAlongDim&lt; StartEdge, InterfaceTypeSeq, insert\_pos, FoundGrids, OutsideEdge, false &gt;**](structconnectivity__details_1_1CollectGridsAlongDim_3_01StartEdge_00_01InterfaceTypeSeq_00_01ins70deef724c6e45ed62db534c3d9697ec.md) _Specialisation of_ [_**CollectGridsAlongDim**_](structconnectivity__details_1_1CollectGridsAlongDim.md) _to stop when there are no more grids._
* **struct** [**connectivity\_details::CollectInterfacesAlongDim**](structconnectivity__details_1_1CollectInterfacesAlongDim.md) _A class which collects interfaces along a given dimension on a specified direction from a starting edge._ 
* **struct** [**connectivity\_details::CollectInterfacesAlongDim&lt; StartEdge, InterfaceTypeSeq, insert\_pos, FoundInterfaces, MatchingEdge, false &gt;**](structconnectivity__details_1_1CollectInterfacesAlongDim_3_01StartEdge_00_01InterfaceTypeSeq_00_b2108f65f3430e895714f416a2f43701.md) _Specialisation of_ [_**CollectInterfacesAlongDim**_](structconnectivity__details_1_1CollectInterfacesAlongDim.md) _to iterate recursively over the interfaces on the dimension._
* **struct** [**connectivity\_details::CollectInterfacesAlongDim&lt; StartEdge, InterfaceTypeSeq, insert\_pos, FoundInterfaces, MatchingEdge, true &gt;**](structconnectivity__details_1_1CollectInterfacesAlongDim_3_01StartEdge_00_01InterfaceTypeSeq_00_36879d7a164b5ac728612e4a981c6d65.md) _Specialisation of_ [_**CollectInterfacesAlongDim**_](structconnectivity__details_1_1CollectInterfacesAlongDim.md) _to stop when the interface has already been identified (due to periodicity)._
* **struct** [**connectivity\_details::CollectInterfacesAlongDim&lt; StartEdge, InterfaceTypeSeq, insert\_pos, FoundInterfaces, OutsideEdge, false &gt;**](structconnectivity__details_1_1CollectInterfacesAlongDim_3_01StartEdge_00_01InterfaceTypeSeq_00_ebd86d7b2345baf351562d16964c47d9.md) _Specialisation of_ [_**CollectInterfacesAlongDim**_](structconnectivity__details_1_1CollectInterfacesAlongDim.md) _to stop when there are no more interfaces._
* **struct** [**connectivity\_details::EnforceFirstInterfaceEdge**](structconnectivity__details_1_1EnforceFirstInterfaceEdge.md) _A class to flip the edges in an interface to ensure that the correct edge comes first._ 
* **struct** [**connectivity\_details::EnforceFirstInterfaceEdge&lt;::Interface&lt; Edge2, FirstEdge, Orientations &gt;, FirstEdge &gt;**](structconnectivity__details_1_1EnforceFirstInterfaceEdge_3_1_1Interface_3_01Edge2_00_01FirstEdged69ce672ec5713276e61b0743e3351f4.md) _Specialisation of_ [_**EnforceFirstInterfaceEdge**_](structconnectivity__details_1_1EnforceFirstInterfaceEdge.md) _for an interface which needs rearranging._
* **struct** [**connectivity\_details::EnforceFirstInterfaceEdge&lt;::Interface&lt; FirstEdge, Edge2, Orientations &gt;, FirstEdge &gt;**](structconnectivity__details_1_1EnforceFirstInterfaceEdge_3_1_1Interface_3_01FirstEdge_00_01Edge250b3559d62afd5e1fb475939efa70e42.md) _Specialisation of_ [_**EnforceFirstInterfaceEdge**_](structconnectivity__details_1_1EnforceFirstInterfaceEdge.md) _for an interface which is already correctly arranged._
* **struct** [**connectivity\_details::ExtractEdges**](structconnectivity__details_1_1ExtractEdges.md) _Struct to extract all the edges of a sequence of interfaces._ 
* **struct** [**connectivity\_details::ExtractEdges&lt; ddc::TypeSeq&lt; Interfaces... &gt; &gt;**](structconnectivity__details_1_1ExtractEdges_3_01ddc_1_1TypeSeq_3_01Interfaces_8_8_8_01_4_01_4.md) _Struct to extract all the edges of a sequence of interfaces._ 
* **struct** [**connectivity\_details::ExtractPatches**](structconnectivity__details_1_1ExtractPatches.md) _A class to find all the patches used by the various edges._ 
* **struct** [**connectivity\_details::ExtractPatches&lt; ddc::TypeSeq&lt; EdgeType1, EdgeTypes... &gt; &gt;**](structconnectivity__details_1_1ExtractPatches_3_01ddc_1_1TypeSeq_3_01EdgeType1_00_01EdgeTypes_8_8_8_01_4_01_4.md) _Specialisation of_ [_**ExtractPatches**_](structconnectivity__details_1_1ExtractPatches.md) _to iterate recursively over the edge type sequence._
* **struct** [**connectivity\_details::ExtractPatches&lt; ddc::TypeSeq&lt;&gt; &gt;**](structconnectivity__details_1_1ExtractPatches_3_01ddc_1_1TypeSeq_3_4_01_4.md) _Specialisation of_ [_**ExtractPatches**_](structconnectivity__details_1_1ExtractPatches.md) _for an empty patch list._
* **struct** [**connectivity\_details::FindInterface**](structconnectivity__details_1_1FindInterface.md) _A class to locate an interface which contains the specified edge._ 
* **struct** [**connectivity\_details::FindInterface&lt; Edge, ddc::TypeSeq&lt; Interface1, RemainingInterfaceTypes... &gt; &gt;**](structconnectivity__details_1_1FindInterface_3_01Edge_00_01ddc_1_1TypeSeq_3_01Interface1_00_01Re9a613ed41c91d250bbda6f232579e462.md) _Specialisation of_ [_**FindInterface**_](structconnectivity__details_1_1FindInterface.md) _to iterate recursively over the interface type sequence._
* **struct** [**connectivity\_details::FindInterface&lt; Edge, ddc::TypeSeq&lt;::Interface&lt; Edge, OEdge, Orientations &gt;, RemainingInterfaceTypes... &gt; &gt;**](structconnectivity__details_1_1FindInterface_3_01Edge_00_01ddc_1_1TypeSeq_3_1_1Interface_3_01Edg7548375c29d9adc73538674e82ae95ac.md) _Specialisation of_ [_**FindInterface**_](structconnectivity__details_1_1FindInterface.md) _for the case where Edge1 from the first interface matches_[_**Edge**_](structEdge.md) _._
* **struct** [**connectivity\_details::FindInterface&lt; Edge, ddc::TypeSeq&lt;::Interface&lt; OEdge, Edge, Orientations &gt;, RemainingInterfaceTypes... &gt; &gt;**](structconnectivity__details_1_1FindInterface_3_01Edge_00_01ddc_1_1TypeSeq_3_1_1Interface_3_01OEdcf579b47e460dc35ee239300e37577bd.md) _Specialisation of_ [_**FindInterface**_](structconnectivity__details_1_1FindInterface.md) _for the case where Edge1 from the second interface matches_[_**Edge**_](structEdge.md) _._
* **struct** [**connectivity\_details::FindInterface&lt; Edge, ddc::TypeSeq&lt;&gt; &gt;**](structconnectivity__details_1_1FindInterface_3_01Edge_00_01ddc_1_1TypeSeq_3_4_01_4.md) _Specialisation of_ [_**FindInterface**_](structconnectivity__details_1_1FindInterface.md) _for an empty interface list._
* **struct** [**connectivity\_details::FindPatch**](structconnectivity__details_1_1FindPatch.md) _A class to locate a patch which contains the specified grid._ 
* **struct** [**connectivity\_details::FindPatch&lt; Grid1D, ddc::TypeSeq&lt; Patch1, RemainingPatchTypes... &gt; &gt;**](structconnectivity__details_1_1FindPatch_3_01Grid1D_00_01ddc_1_1TypeSeq_3_01Patch1_00_01RemainingPatchTypes_8_8_8_01_4_01_4.md) 
* **struct** [**connectivity\_details::FindPatch&lt; Grid1D, ddc::TypeSeq&lt;&gt; &gt;**](structconnectivity__details_1_1FindPatch_3_01Grid1D_00_01ddc_1_1TypeSeq_3_4_01_4.md) _Specialisation of_ [_**FindPatch**_](structconnectivity__details_1_1FindPatch.md) _for an empty patch list._
* **struct** [**connectivity\_details::FindPatchImpl**](structconnectivity__details_1_1FindPatchImpl.md) _Helper for_ [_**FindPatch**_](structconnectivity__details_1_1FindPatch.md) _which either returns the first patch in the type sequence (if it contains the grid) or continues the search over the remaining patches._
* **struct** [**connectivity\_details::FindPatchImpl&lt; Grid1D, ddc::TypeSeq&lt; Patch1, RemainingPatchTypes... &gt;, false &gt;**](structconnectivity__details_1_1FindPatchImpl_3_01Grid1D_00_01ddc_1_1TypeSeq_3_01Patch1_00_01Rema719fedd1c49728e1b817d795613a178c.md) _Specialisation of_ [_**FindPatchImpl**_](structconnectivity__details_1_1FindPatchImpl.md) _to iterate recursively over the patch type sequence._
* **struct** [**connectivity\_details::FindPatchImpl&lt; Grid1D, ddc::TypeSeq&lt; Patch1, RemainingPatchTypes... &gt;, true &gt;**](structconnectivity__details_1_1FindPatchImpl_3_01Grid1D_00_01ddc_1_1TypeSeq_3_01Patch1_00_01Remaf6552449b60d10fbdc68783fc4df2a48.md) _Specialisation of_ [_**FindPatchImpl**_](structconnectivity__details_1_1FindPatchImpl.md) _for the case where the first patch contains the grid._
* **struct** [**connectivity\_details::FindPatches**](structconnectivity__details_1_1FindPatches.md) _A class to locate the patches which contain the specified grids._ 
* **struct** [**connectivity\_details::FindPatches&lt; ddc::TypeSeq&lt; Grids... &gt;, PatchTypeSeq &gt;**](structconnectivity__details_1_1FindPatches_3_01ddc_1_1TypeSeq_3_01Grids_8_8_8_01_4_00_01PatchTypeSeq_01_4.md) _Specialisation of_ [_**FindPatches**_](structconnectivity__details_1_1FindPatches.md) _to unpack the grids._
* **struct** [**connectivity\_details::FindRelevantIdxRangeType**](structconnectivity__details_1_1FindRelevantIdxRangeType.md) _A class to find any index range types which contain an index range defined on the provided grid. E.g. Grid1, std::tuple&lt;IdxRange&lt;Grid1, Grid2&gt;, IdxRange&lt;Grid3,Grid4&gt;&gt; will find: ddc::TypeSeq&lt;IdxRange&lt;Grid1, Grid2&gt;&gt;._ 
* **struct** [**connectivity\_details::FindRelevantIdxRangeType&lt; QueryGrid1D, std::tuple&lt; IdxRangeHead, IdxRangeTypes... &gt; &gt;**](structconnectivity__details_1_1FindRelevantIdxRangeType_3_01QueryGrid1D_00_01std_1_1tuple_3_01Id3b131c802b30082f4412eb4689d6d53b.md) _Specialisation of_ [_**FindRelevantIdxRangeType**_](structconnectivity__details_1_1FindRelevantIdxRangeType.md) _to iterate recursively over the possible index range types._
* **struct** [**connectivity\_details::FindRelevantIdxRangeType&lt; QueryGrid1D, std::tuple&lt;&gt; &gt;**](structconnectivity__details_1_1FindRelevantIdxRangeType_3_01QueryGrid1D_00_01std_1_1tuple_3_4_01_4.md) _Specialisation of_ [_**FindRelevantIdxRangeType**_](structconnectivity__details_1_1FindRelevantIdxRangeType.md) _for an empty list of index range types._
* **struct** [**connectivity\_details::PatchConnection**](structconnectivity__details_1_1PatchConnection.md) _A class which finds all interfaces connected to a given patch._ 
* **struct** [**connectivity\_details::PatchConnection&lt; Patch, ddc::TypeSeq&lt; InterfaceType &gt; &gt;**](structconnectivity__details_1_1PatchConnection_3_01Patch_00_01ddc_1_1TypeSeq_3_01InterfaceType_01_4_01_4.md) _Specialisation of_ [_**PatchConnection**_](structconnectivity__details_1_1PatchConnection.md) _for an interface list with one element._
* **struct** [**connectivity\_details::PatchConnection&lt; Patch, ddc::TypeSeq&lt; InterfaceType1, RemainingInterfaceTypes... &gt; &gt;**](structconnectivity__details_1_1PatchConnection_3_01Patch_00_01ddc_1_1TypeSeq_3_01InterfaceType1_06c0add68931ef7e3252d237eeb2c9f3.md) _Specialisation of_ [_**PatchConnection**_](structconnectivity__details_1_1PatchConnection.md) _to iterate recursively over the interface type sequence._
* **struct** [**connectivity\_details::PatchConnection&lt; Patch, ddc::TypeSeq&lt;&gt; &gt;**](structconnectivity__details_1_1PatchConnection_3_01Patch_00_01ddc_1_1TypeSeq_3_4_01_4.md) _Specialisation of_ [_**PatchConnection**_](structconnectivity__details_1_1PatchConnection.md) _for an empty interface list._
* **struct** [**connectivity\_details::PatchIdsAreUnique**](structconnectivity__details_1_1PatchIdsAreUnique.md) _A class to check that all the patches in a type sequence have different ids._ 
* **struct** [**connectivity\_details::PatchIdsAreUnique&lt; ddc::TypeSeq&lt; Patches... &gt; &gt;**](structconnectivity__details_1_1PatchIdsAreUnique_3_01ddc_1_1TypeSeq_3_01Patches_8_8_8_01_4_01_4.md) _Specialisation of_ [_**PatchIdsAreUnique**_](structconnectivity__details_1_1PatchIdsAreUnique.md) _to unpack the patches._
* **struct** [**connectivity\_details::PatchesShareDims**](structconnectivity__details_1_1PatchesShareDims.md) _Struct to identify if all the patches are on the same continuous dimensions._ 
* **struct** [**connectivity\_details::PatchesShareDims&lt; ddc::TypeSeq&lt; Patch0, Patches... &gt; &gt;**](structconnectivity__details_1_1PatchesShareDims_3_01ddc_1_1TypeSeq_3_01Patch0_00_01Patches_8_8_8_01_4_01_4.md) _Struct to identify if all the patches are on the same continuous dimensions._ 
* **struct** [**connectivity\_details::SelectRelevantIdxRangeType**](structconnectivity__details_1_1SelectRelevantIdxRangeType.md) _A class to create a type sequence which contains the index range if it can be used to index the grid._ 
* **struct** [**connectivity\_details::SelectRelevantIdxRangeType&lt; QueryGrid1D, IdxRange&lt; IdxRangeGrids... &gt; &gt;**](structconnectivity__details_1_1SelectRelevantIdxRangeType_3_01QueryGrid1D_00_01IdxRange_3_01IdxRangeGrids_8_8_8_01_4_01_4.md) _Specialisation of_ [_**SelectRelevantIdxRangeType**_](structconnectivity__details_1_1SelectRelevantIdxRangeType.md) _to get access to the grids in the index range._
* **struct** [**connectivity\_details::StripOutsideEdges**](structconnectivity__details_1_1StripOutsideEdges.md) _A class which finds all edges which are not_ [_**OutsideEdge**_](structOutsideEdge.md) _types._
* **struct** [**connectivity\_details::StripOutsideEdges&lt; ddc::TypeSeq&lt; EdgeType1, RemainingEdgeTypes... &gt; &gt;**](structconnectivity__details_1_1StripOutsideEdges_3_01ddc_1_1TypeSeq_3_01EdgeType1_00_01RemainingEdgeTypes_8_8_8_01_4_01_4.md) _Specialisation of_ [_**StripOutsideEdges**_](structconnectivity__details_1_1StripOutsideEdges.md) _to iterate recursively over the edge type sequence._
* **struct** [**connectivity\_details::StripOutsideEdges&lt; ddc::TypeSeq&lt;&gt; &gt;**](structconnectivity__details_1_1StripOutsideEdges_3_01ddc_1_1TypeSeq_3_4_01_4.md) _Specialisation of_ [_**StripOutsideEdges**_](structconnectivity__details_1_1StripOutsideEdges.md) _for an empty list of edges._
* **struct** [**connectivity\_details::SwapExtremity**](structconnectivity__details_1_1SwapExtremity.md) _A class to get the opposite edge of a grid line from one of the edges._ 
* **struct** [**connectivity\_details::SwapExtremity&lt; Edge&lt; Patch, Grid1D, BACK &gt; &gt;**](structconnectivity__details_1_1SwapExtremity_3_01Edge_3_01Patch_00_01Grid1D_00_01BACK_01_4_01_4.md) _Specialisation of_ [_**SwapExtremity**_](structconnectivity__details_1_1SwapExtremity.md) _for an edge at the back end of a grid line._
* **struct** [**connectivity\_details::SwapExtremity&lt; Edge&lt; Patch, Grid1D, FRONT &gt; &gt;**](structconnectivity__details_1_1SwapExtremity_3_01Edge_3_01Patch_00_01Grid1D_00_01FRONT_01_4_01_4.md) _Specialisation of_ [_**SwapExtremity**_](structconnectivity__details_1_1SwapExtremity.md) _for an edge at the front end of a grid line._
* **struct** [**connectivity\_details::ToTuple**](structconnectivity__details_1_1ToTuple.md) _A class to convert a type sequence to a tuple type._ 
* **struct** [**connectivity\_details::ToTuple&lt; ddc::TypeSeq&lt; I... &gt; &gt;**](structconnectivity__details_1_1ToTuple_3_01ddc_1_1TypeSeq_3_01I_8_8_8_01_4_01_4.md) _Specialisation of_ [_**ToTuple**_](structconnectivity__details_1_1ToTuple.md) _for type sequences._
* **struct** [**detail\_poisson::TensorBSplineStash**](structdetail__poisson_1_1TensorBSplineStash.md) _The values and first derivatives of the non-zero 1D B-splines at the 1D quadrature points._ 
* **struct** [**is\_patch**](structis__patch.md) _A type trait to determine whether a type is a_ [_**Patch**_](structPatch.md) _, i.e. either an instantiation of_[_**Patch**_](structPatch.md) _or a class deriving from such an instantiation._
* **struct** [**metric\_tensor\_detail::IdxPlaceholder**](structmetric__tensor__detail_1_1IdxPlaceholder.md) _A struct to obtain a Idx containing PlaceholderGrids associated with a coordinate._ 
* **struct** [**metric\_tensor\_detail::IdxPlaceholder&lt; Coord&lt; Dims... &gt; &gt;**](structmetric__tensor__detail_1_1IdxPlaceholder_3_01Coord_3_01Dims_8_8_8_01_4_01_4.md) _A struct to obtain a Idx containing PlaceholderGrids associated with a coordinate._ 
* **struct** [**polar\_foot\_finder\_details::ElementwiseChoice**](structpolar__foot__finder__details_1_1ElementwiseChoice.md) 
* **struct** [**polar\_foot\_finder\_details::ElementwiseChoice&lt; FootFindingSpace::LOGICAL, AdvectionFieldSpace::LOGICAL, GridR, GridTheta, IdxRangeOperator, RThetaAdvectionEvaluator, AdvecCoefField, TimeStepperBuilder, LogicalToPhysicalMapping &gt;**](structpolar__foot__finder__details_1_1ElementwiseChoice_3_01FootFindingSpace_1_1LOGICAL_00_01Adv740065543af7658e7ff9fc9e64d77611.md) _Selects_ [_**ElementwiseLogicalAdvLogicalFootFinderMem**_](classpolar__foot__finder__details_1_1ElementwiseLogicalAdvLogicalFootFinderMem.md) _for logical advection with foot-finding in logical space._
* **struct** [**polar\_foot\_finder\_details::ElementwiseChoice&lt; FootFindingSpace::PHYSICAL, AdvectionFieldSpace::LOGICAL, GridR, GridTheta, IdxRangeOperator, RThetaAdvectionEvaluator, AdvecCoefField, TimeStepperBuilder, LogicalToPhysicalMapping &gt;**](structpolar__foot__finder__details_1_1ElementwiseChoice_3_01FootFindingSpace_1_1PHYSICAL_00_01Ad3551d0dba544ea9678328f5e046fdf7c.md) _Selects_ [_**ElementwiseLogicalAdvPseudoPhysFootFinderMem**_](classpolar__foot__finder__details_1_1ElementwiseLogicalAdvPseudoPhysFootFinderMem.md) _(using the physical mapping directly) for logical advection with foot-finding in physical space._
* **struct** [**polar\_foot\_finder\_details::ElementwiseChoice&lt; FootFindingSpace::PHYSICAL, AdvectionFieldSpace::PHYSICAL, GridR, GridTheta, IdxRangeOperator, RThetaAdvectionEvaluator, AdvecCoefField, TimeStepperBuilder, LogicalToPhysicalMapping &gt;**](structpolar__foot__finder__details_1_1ElementwiseChoice_3_01FootFindingSpace_1_1PHYSICAL_00_01Ade857839a3fb92baaf6bd919a12083d58.md) _Selects_ [_**ElementwisePhysicalAdvPhysicalFootFinderMem**_](classpolar__foot__finder__details_1_1ElementwisePhysicalAdvPhysicalFootFinderMem.md) _for physical advection with foot-finding in physical space._
* **struct** [**polar\_foot\_finder\_details::ElementwiseChoice&lt; FootFindingSpace::PSEUDO\_PHYSICAL, AdvectionFieldSpace::LOGICAL, GridR, GridTheta, IdxRangeOperator, RThetaAdvectionEvaluator, AdvecCoefField, TimeStepperBuilder, LogicalToPhysicalMapping &gt;**](structpolar__foot__finder__details_1_1ElementwiseChoice_3_01FootFindingSpace_1_1PSEUDO__PHYSICAL9dd916595d37c4cd6c60dc439602516d.md) _Selects_ [_**ElementwiseLogicalAdvPseudoPhysFootFinderMem**_](classpolar__foot__finder__details_1_1ElementwiseLogicalAdvPseudoPhysFootFinderMem.md) _(circular pseudo-physical mapping) for logical advection with foot-finding in pseudo-physical space._
* **struct** [**polar\_foot\_finder\_details::ElementwiseChoice&lt; FootFindingSpace::PSEUDO\_PHYSICAL, AdvectionFieldSpace::PHYSICAL, GridR, GridTheta, IdxRangeOperator, RThetaAdvectionEvaluator, AdvecCoefField, TimeStepperBuilder, LogicalToPhysicalMapping &gt;**](structpolar__foot__finder__details_1_1ElementwiseChoice_3_01FootFindingSpace_1_1PSEUDO__PHYSICAL0e03af03e715868452e393a1a59b4674.md) _Selects_ [_**ElementwisePhysicalAdvPseudoPhysicalFootFinderMem**_](classpolar__foot__finder__details_1_1ElementwisePhysicalAdvPseudoPhysicalFootFinderMem.md) _for physical advection with foot-finding in pseudo-physical space._
* **struct** [**tensor\_tools::GetContravariantDims**](structtensor__tools_1_1GetContravariantDims.md) _A class to get a VectorIndexSet containing only contravariant dimensions._ 
* **struct** [**tensor\_tools::GetContravariantDims&lt; VectorIndexSet&lt; Dims... &gt; &gt;**](structtensor__tools_1_1GetContravariantDims_3_01VectorIndexSet_3_01Dims_8_8_8_01_4_01_4.md) _A class to get a VectorIndexSet containing only contravariant dimensions._ 
* **struct** [**tensor\_tools::GetCovariantDims**](structtensor__tools_1_1GetCovariantDims.md) _A class to get a VectorIndexSet containing only covariant dimensions._ 
* **struct** [**tensor\_tools::GetCovariantDims&lt; VectorIndexSet&lt; Dims... &gt; &gt;**](structtensor__tools_1_1GetCovariantDims_3_01VectorIndexSet_3_01Dims_8_8_8_01_4_01_4.md) _A class to get a VectorIndexSet containing only covariant dimensions._ 
* **struct** [**tensor\_tools::VectorIndexIdMap**](structtensor__tools_1_1VectorIndexIdMap.md) _A class representing a vector index identifier._ 
* **struct** [**tensor\_tools::is\_contravariant\_vector\_index\_set**](structtensor__tools_1_1is__contravariant__vector__index__set.md) 
* **struct** [**tensor\_tools::is\_contravariant\_vector\_index\_set&lt; VectorIndexSet&lt; Dims... &gt; &gt;**](structtensor__tools_1_1is__contravariant__vector__index__set_3_01VectorIndexSet_3_01Dims_8_8_8_01_4_01_4.md) _A helper structure to check if all the dimensions in a VectorIndexSet can represent contravariant indices._ 
* **struct** [**tensor\_tools::is\_covariant\_vector\_index\_set**](structtensor__tools_1_1is__covariant__vector__index__set.md) 
* **struct** [**tensor\_tools::is\_covariant\_vector\_index\_set&lt; VectorIndexSet&lt; Dims... &gt; &gt;**](structtensor__tools_1_1is__covariant__vector__index__set_3_01VectorIndexSet_3_01Dims_8_8_8_01_4_01_4.md) _A helper structure to check if all the dimensions in a VectorIndexSet can represent covariant indices._ 
* **struct** [**tensor\_tools::vector\_index\_set\_dual**](structtensor__tools_1_1vector__index__set__dual.md) _A helper structure to find a VectorIndexSet describing the covariant indices from a VectorIndexSet describing contravariant indices or to find a VectorIndexSet describing the contravariant indices from a VectorIndexSet describing covariant indices._ 
* **struct** [**tensor\_tools::vector\_index\_set\_dual&lt; VectorIndexSet&lt; Dims... &gt; &gt;**](structtensor__tools_1_1vector__index__set__dual_3_01VectorIndexSet_3_01Dims_8_8_8_01_4_01_4.md) _The implementation of_ [_**vector\_index\_set\_dual**_](structtensor__tools_1_1vector__index__set__dual.md) _for a VectorIndexSet._
* **struct** [**vector\_mapper\_detail::EvaluationCoord**](structvector__mapper__detail_1_1EvaluationCoord.md) _The type of the coordinate at which a mapping or a metric tensor is evaluated._ 
* **struct** [**vector\_mapper\_detail::EvaluationCoord&lt; Mapping &gt;**](structvector__mapper__detail_1_1EvaluationCoord_3_01Mapping_01_4.md) _The type of the coordinate at which the Jacobian of a mapping is evaluated._ 
* **struct** [**vector\_mapper\_detail::EvaluationCoord&lt; MetricTensorType &gt;**](structvector__mapper__detail_1_1EvaluationCoord_3_01MetricTensorType_01_4.md) _The type of the coordinate at which a metric tensor is evaluated._ 
* **class** **gko::EnablePolymorphicObject< InfNormResidual< Kokkos::DefaultExecutionSpace >, gko::stop::Criterion >**    
    * **class** [**InfNormResidual**](classInfNormResidual.md) _A Ginkgo stopping criterion based on the infinite norm of the residual._ 
* **class** **ddc::DiscreteDimension**    
    * **class** [**Moments**](classMoments.md) [_**Moments**_](classMoments.md) _discrete dimension to access constant attributes related to fluid moments._    
        * **struct** [**GridMom**](structGridMom.md) 
    * **class** [**NonUniformLagrangeBasis**](classNonUniformLagrangeBasis.md) _Class describing Lagrange polynomials on a uniform grid._ 
    * **class** [**PolarBSplines**](classPolarBSplines.md) 
    * **class** [**SpeciesInformation**](classSpeciesInformation.md) [_**Species**_](structSpecies.md) _discrete dimension to access constant attributes related to species._    
        * **struct** [**Species**](structSpecies.md) 
    * **class** [**TriangularBernsteinPolynomialBasis**](classTriangularBernsteinPolynomialBasis.md) _A class which evaluates the triangular Bernstein polynomials._ 
    * **class** [**UniformLagrangeBasis**](classUniformLagrangeBasis.md) _Class describing Lagrange polynomials on a uniform grid._ 
    * **class** [**Moments**](classMoments.md) [_**Moments**_](classMoments.md) _discrete dimension to access constant attributes related to fluid moments._    
        * **struct** [**GridMom**](structGridMom.md) 
    * **struct** [**GyroAverageOperator::CoeffList**](structGyroAverageOperator_1_1CoeffList.md) _Dimension indexing the sample points (must be public to comply with nvcc rules)._ 
    * **struct** [**MPIDim**](structMPIDim.md) _An internal tag used to dsecribe an artificial dimension describing the MPI rank where the scattered information will be sent to or where the gathered information will be collected from._ 
    * **class** [**TriangularBernsteinPolynomialBasis**](classTriangularBernsteinPolynomialBasis.md) _A class which evaluates the triangular Bernstein polynomials._ 
    * **class** [**PolarBSplines**](classPolarBSplines.md) 
    * **class** [**SpeciesInformation**](classSpeciesInformation.md) [_**Species**_](structSpecies.md) _discrete dimension to access constant attributes related to species._    
        * **struct** [**Species**](structSpecies.md) 
    * **struct** [**metric\_tensor\_detail::PlaceholderGrid**](structmetric__tensor__detail_1_1PlaceholderGrid.md) _A placeholder grid used to check that a metric tensor can be evaluated at an index. It is never instantiated in a discrete space._ 
* **class** **detail::NonUniformLagrangeBasisBase**    
    * **class** [**NonUniformLagrangeBasis**](classNonUniformLagrangeBasis.md) _Class describing Lagrange polynomials on a uniform grid._ 
* **class** **IAdvectionV< IdxRangeFdistribu, IdxRangeSpatial >**    
    * **class** [**NullAdvectionVelocity**](classNullAdvectionVelocity.md) _This is a class which imitates a velocity advection. It inherits from IAdvectionV and can be used as an advection operator but does not actually modify the distribution function. This can be useful for debugging purposes._ 
* **class** **detail::UniformLagrangeBasisBase**    
    * **class** [**UniformLagrangeBasis**](classUniformLagrangeBasis.md) _Class describing Lagrange polynomials on a uniform grid._ 
* **class** **std::conditional_t< BsplineOnUniformCellsR, ddc::UniformBSplines< R, BSDegreeR, R::PERIODIC >, ddc::NonUniformBSplines< R, BSDegreeR, R::PERIODIC > >**    
    * **struct** [**BSplinesR**](structBSplinesR.md) 
* **class** **std::conditional_t< BsplineOnUniformCellsTheta, ddc::UniformBSplines< Theta, BSDegreeTheta, Theta::PERIODIC >, ddc::NonUniformBSplines< Theta, BSDegreeTheta, Theta::PERIODIC > >**    
    * **struct** [**BSplinesTheta**](structBSplinesTheta.md) 
* **class** **std::conditional_t< uniform_edge_v, UniformGridBase< Vx >, NonUniformGridBase< Vx > >**    
    * **struct** [**CollisionsIntra::GhostedVx**](structCollisionsIntra_1_1GhostedVx.md) 
    * **struct** [**CollisionsIntra::GhostedVxStaggered**](structCollisionsIntra_1_1GhostedVxStaggered.md) 
* **class** **NonUniformGridBase< PDEDim >**    
    * **struct** [**FEM1DPoissonSolver::GridPDEDimQ**](structFEM1DPoissonSolver_1_1GridPDEDimQ.md) _The grid of quadrature points along the PDEDim direction._ 
* **class** **ddc::NonUniformBSplines< PDEDim, InputBSplines::degree(), PDEDim::PERIODIC >**    
    * **struct** [**FEM1DPoissonSolver::HiddenFEMBSplines**](structFEM1DPoissonSolver_1_1HiddenFEMBSplines.md) 
* **class** **ddc::PeriodicSampling< ddc::Fourier< Dim > >**    
    * **struct** [**FFTPoissonSolver&lt; IdxRange&lt; GridPDEDim1D... &gt;, IdxRangeFull, ExecSpace, DataType, LayoutSpace &gt;::GridFourier**](structFFTPoissonSolver_3_01IdxRange_3_01GridPDEDim1D_8_8_8_01_4_00_01IdxRangeFull_00_01ExecSpace08643bb19194ad52eddd8dcdca1c1cd8.md) 
* **class** **UniformGridBase< Mu >**    
    * **struct** [**GridMu**](structGridMu.md) 
* **class** **NonUniformGridBase< R >**    
    * **struct** [**GridR**](structGridR.md) 
    * **struct** [**PolarSplineFEMPoissonLikeSolver::QDimRMesh**](structPolarSplineFEMPoissonLikeSolver_1_1QDimRMesh.md) _Tag the first dimension for the quadrature mesh._ 
* **class** **NonUniformGridBase< Theta >**    
    * **struct** [**GridTheta**](structGridTheta.md) 
    * **struct** [**PolarSplineFEMPoissonLikeSolver::QDimThetaMesh**](structPolarSplineFEMPoissonLikeSolver_1_1QDimThetaMesh.md) _Tag the second dimension for the quadrature mesh._ 
* **class** **UniformGridBase< Vpar >**    
    * **struct** [**GridVpar**](structGridVpar.md) 
* **class** **std::conditional_t< GRID_VX_UNIFORM, UniformGridBase< Vx >, NonUniformGridBase< Vx > >**    
    * **struct** [**GridVx**](structGridVx.md) 
* **class** **UniformGridBase< Vy >**    
    * **struct** [**GridVy**](structGridVy.md) 
* **class** **std::conditional_t< GRID_X_UNIFORM, UniformGridBase< X >, NonUniformGridBase< X > >**    
    * **struct** [**GridX**](structGridX.md) 
* **class** **UniformGridBase< X >**    
    * **struct** [**GridX**](structGridX.md) 
* **class** **UniformGridBase< Y >**    
    * **struct** [**GridY**](structGridY.md) 
    * **struct** [**GridY**](structGridY.md) 
* **class** **NonUniformGridBase< T::continuous_dimension_type >**    
    * **struct** [**NonUniformLagrangeKnots**](structNonUniformLagrangeKnots.md) 
* **class** **std::conditional_t< BSplinesROriginal::is_uniform(), ddc::UniformBSplines< R, BSplinesROriginal::degree(), R::PERIODIC >, ddc::NonUniformBSplines< R, BSplinesROriginal::degree(), R::PERIODIC > >**    
    * **struct** [**RefinedDiscretePoloidalCSSplineMappingBuilder::BSplinesRRefined**](structRefinedDiscretePoloidalCSSplineMappingBuilder_1_1BSplinesRRefined.md) _The type of the radial B-splines on which the new mapping will be defined._ 
* **class** **std::conditional_t< BSplinesThetaOriginal::is_uniform(), ddc::UniformBSplines< Theta, BSplinesThetaOriginal::degree(), Theta::PERIODIC >, ddc::NonUniformBSplines< Theta, BSplinesThetaOriginal::degree(), Theta::PERIODIC > >**    
    * **struct** [**RefinedDiscretePoloidalCSSplineMappingBuilder::BSplinesThetaRefined**](structRefinedDiscretePoloidalCSSplineMappingBuilder_1_1BSplinesThetaRefined.md) _The type of the poloidal B-splines on which the new mapping will be defined._ 
* **class** **GrevillePointsR::interpolation_discrete_dimension_type**    
    * **struct** [**RefinedDiscretePoloidalCSSplineMappingBuilder::GridRRefined**](structRefinedDiscretePoloidalCSSplineMappingBuilder_1_1GridRRefined.md) _The type of the grid of radial points on which the new mapping will be defined._ 
* **class** **GrevillePointsTheta::interpolation_discrete_dimension_type**    
    * **struct** [**RefinedDiscretePoloidalCSSplineMappingBuilder::GridThetaRefined**](structRefinedDiscretePoloidalCSSplineMappingBuilder_1_1GridThetaRefined.md) _The type of the grid of poloidal points on which the new mapping will be defined._ 
* **class** **UniformGridBase< T::continuous_dimension_type >**    
    * **struct** [**UniformLagrangeKnots**](structUniformLagrangeKnots.md) 
* **class** **std::false_type**    
    * **struct** [**ddcHelper::is\_non\_uniform\_interpolation\_points**](structddcHelper_1_1is__non__uniform__interpolation__points.md) 
    * **struct** [**ddcHelper::is\_non\_uniform\_interpolation\_points&lt; NonUniformInterpolationPoints&lt; BSplines, BcXmin, BcXmax &gt; &gt;**](structddcHelper_1_1is__non__uniform__interpolation__points_3_01NonUniformInterpolationPoints_3_047d1c8570873e3c052e2e394afcf9270.md) 
    * **struct** [**is\_edge**](structis__edge.md) _A type trait to check if a type is an edge (an_ [_**Edge**_](structEdge.md) _or an_[_**OutsideEdge**_](structOutsideEdge.md) _)._
    * **struct** [**is\_edge&lt; Edge&lt; Patch, Grid1D, extremity\_val &gt; &gt;**](structis__edge_3_01Edge_3_01Patch_00_01Grid1D_00_01extremity__val_01_4_01_4.md) _Specialisation of_ [_**is\_edge**_](structis__edge.md) _for an_[_**Edge**_](structEdge.md) _of a patch._
    * **struct** [**is\_edge&lt; OutsideEdge &gt;**](structis__edge_3_01OutsideEdge_01_4.md) _Specialisation of_ [_**is\_edge**_](structis__edge.md) _for the_[_**OutsideEdge**_](structOutsideEdge.md) _._
    * **struct** [**is\_onion\_patch\_locator**](structis__onion__patch__locator.md) _Struct to identify if the patch locator is adapted to onion geometry._ 
    * **struct** [**is\_onion\_patch\_locator&lt; OnionPatchLocator&lt; MultipatchIdxRanges, LogicalToPhysicalMapping, PhysicalToLogicalMapping, ExecSpace &gt; &gt;**](structis__onion__patch__locator_3_01OnionPatchLocator_3_01MultipatchIdxRanges_00_01LogicalToPhys15c96379834346672a2b2d644897e91f.md) 
    * **struct** [**tensor\_tools::is\_vector\_index\_set**](structtensor__tools_1_1is__vector__index__set.md) _A helper structure to recognise a VectorIndexSet type._ 
    * **struct** [**tensor\_tools::is\_vector\_index\_set&lt; VectorIndexSet&lt; Dims... &gt; &gt;**](structtensor__tools_1_1is__vector__index__set_3_01VectorIndexSet_3_01Dims_8_8_8_01_4_01_4.md) 
* **class** **std::true_type**    
    * **struct** [**ddcHelper::is\_non\_uniform\_interpolation\_points&lt; NonUniformInterpolationPoints&lt; BSplines, BcXmin, BcXmax &gt; &gt;**](structddcHelper_1_1is__non__uniform__interpolation__points_3_01NonUniformInterpolationPoints_3_047d1c8570873e3c052e2e394afcf9270.md) 
    * **struct** [**is\_edge&lt; Edge&lt; Patch, Grid1D, extremity\_val &gt; &gt;**](structis__edge_3_01Edge_3_01Patch_00_01Grid1D_00_01extremity__val_01_4_01_4.md) _Specialisation of_ [_**is\_edge**_](structis__edge.md) _for an_[_**Edge**_](structEdge.md) _of a patch._
    * **struct** [**is\_edge&lt; OutsideEdge &gt;**](structis__edge_3_01OutsideEdge_01_4.md) _Specialisation of_ [_**is\_edge**_](structis__edge.md) _for the_[_**OutsideEdge**_](structOutsideEdge.md) _._
    * **struct** [**is\_onion\_patch\_locator&lt; OnionPatchLocator&lt; MultipatchIdxRanges, LogicalToPhysicalMapping, PhysicalToLogicalMapping, ExecSpace &gt; &gt;**](structis__onion__patch__locator_3_01OnionPatchLocator_3_01MultipatchIdxRanges_00_01LogicalToPhys15c96379834346672a2b2d644897e91f.md) 
    * **struct** [**tensor\_tools::is\_vector\_index\_set&lt; VectorIndexSet&lt; Dims... &gt; &gt;**](structtensor__tools_1_1is__vector__index__set_3_01VectorIndexSet_3_01Dims_8_8_8_01_4_01_4.md) 
* **class** **std::is_base_of::type**    
    * **struct** [**is\_non\_uniform\_lagrange\_basis**](structis__non__uniform__lagrange__basis.md) 
    * **struct** [**is\_uniform\_lagrange\_basis**](structis__uniform__lagrange__basis.md) 

