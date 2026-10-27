# Rigid Bodies (Physics)

Rigid-body entities of the `Physics` sub-module.

Global-DOF entities (one `ConstantFESpace` unknown with one component per
active mode), coupled to the fluid on their wetted surface.  See the
[Rigid Bodies](@ref "Rigid Bodies") guide.

```@docs
HydroElasticFEM.Physics.AbstractRigidBody
HydroElasticFEM.Physics.RigidBody
HydroElasticFEM.Physics.rigid_body_modes
HydroElasticFEM.Physics.num_modes
HydroElasticFEM.Physics.rigid_body_mass_matrix
HydroElasticFEM.Physics.rigid_body_displacement
HydroElasticFEM.Physics.generalized_normal
HydroElasticFEM.Physics.vertical_shape
HydroElasticFEM.Physics.slope_shape
HydroElasticFEM.Physics.hydrostatic_matrix
HydroElasticFEM.Physics.restoring_matrix
HydroElasticFEM.Physics.PrescribedRigidMotion
```

## Connections

```@docs
HydroElasticFEM.Physics.RigidBodySpring
HydroElasticFEM.Physics.RigidBodyJoint
HydroElasticFEM.Physics.point_motion_matrix
HydroElasticFEM.Physics.constraint_matrix
HydroElasticFEM.Physics.num_constraints
HydroElasticFEM.Physics.RigidElasticConnection
HydroElasticFEM.Physics.connection_stiffnesses
```
