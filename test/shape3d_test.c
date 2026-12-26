#include <zeo/zeo_shape3d.h>

void assert_box_to_aabox(void)
{
  zAABox3D aabox;
  zBox3D box;
  zVec3D vert_aabox;
  zVec3D vert_box;
  zVec3D ax, ay;
  int i;
  bool result = true;

  zAABox3DCreate( &aabox, -10, -20, -30, 30, 20, 10 );
  zAABox3DToBox3D( &aabox, &box );
  for( i=0; i<8; i++ ){
    zAABox3DVert( &aabox, i, &vert_aabox );
    zBox3DVert( &box, i, &vert_box );
    if( !zVec3DEqual( &vert_aabox, &vert_box ) ) result = false;
  }
  zAssert( zAABox3DVert + zBox3DVert + zAABox3DToBox3D, result );

  zVec3DCreate( &ax, 1, 1, 0 );
  zVec3DCreate( &ay,-1, 1, 0 );
  zBox3DCreate( &box, ZVEC3DZERO, &ax, &ay, ZVEC3DZ, sqrt(2), sqrt(2), 2 );
  zBox3DToAABox3D( &box, &aabox );
  zVec3DCreate( &vert_aabox,-1,-1,-1 );
  if( !zVec3DEqual( &vert_aabox, &aabox.min ) ) result = false;
  zVec3DCreate( &vert_aabox, 1, 1, 1 );
  if( !zVec3DEqual( &vert_aabox, &aabox.max) ) result = false;
  zAssert( zBox3DToAABox3D, result );
}

void generate_box_rand(zShape3D *box)
{
  zVec3D center, ax, ay, az, tmp;

  zVec3DCreate( &center, zRandF(-3,3), zRandF(-3,3), zRandF(-3,3) );
  zVec3DCreate( &ax, zRandF(-1,1), zRandF(-1,1), zRandF(-1,1) );
  zVec3DCreate( &tmp, zRandF(-1,1), zRandF(-1,1), zRandF(-1,1) );
  zVec3DOrthogonalize( &tmp, &ax, &ay );
  zVec3DOuterProd( &ax, &ay, &az );
  zVec3DNormalizeDRC( &ax, 0 );
  zVec3DNormalizeDRC( &ay, 0 );
  zVec3DNormalizeDRC( &az, 0 );
  zShape3DBoxCreate( box, &center, &ax, &ay, &az, zRandF(0.1,5), zRandF(0.1,5), zRandF(0.1,5) );
}

void assert_shape_inertia(void)
{
  zShape3D box, ph;
  zMat3D i, iph;

  generate_box_rand( &box );
  zShape3DClone( &box, &ph, NULL );
  zShape3DToPH( &ph );
  zAssert( zShape3DVolume, zIsTiny( zShape3DVolume( &box ) - zShape3DVolume( &ph ) ) );

  zShape3DBaryInertia( &box, 1, &i );
  zShape3DBaryInertia( &ph, 1, &iph );
  zMat3DSubDRC( &i, &iph );
  zAssert( zShape3DBaryInertia, zMat3DIsTiny( &i ) );
  zShape3DInertia( &box, 1, &i );
  zShape3DInertia( &ph, 1, &iph );
  zMat3DSubDRC( &i, &iph );
  zAssert( zShape3DInertia, zMat3DIsTiny( &i ) );
  zShape3DDestroy( &box );
  zShape3DDestroy( &ph );
}

void generate_frame_rand(zVec3D *center, zVec3D *ax, zVec3D *ay, zVec3D *az)
{
  zVec3D tmp;

  zVec3DCreate( center, zRandF(-3,3), zRandF(-3,3), zRandF(-3,3) );
  zVec3DCreate( ax, zRandF(-1,1), zRandF(-1,1), zRandF(-1,1) );
  zVec3DCreate( &tmp, zRandF(-1,1), zRandF(-1,1), zRandF(-1,1) );
  zVec3DOrthogonalize( &tmp, ax, ay );
  zVec3DOuterProd( ax, ay, az );
  zVec3DNormalizeDRC( ax, 0 );
  zVec3DNormalizeDRC( ay, 0 );
  zVec3DNormalizeDRC( az, 0 );
}

/* check if a shape is converted to a closed polyhedron with faces oriented outward. */
bool check_shape_to_ph(zShape3D *shape)
{
  bool result;

  if( !zShape3DToPH( shape ) ) return false;
  result = zPH3DIsClosed( zShape3DPH(shape) ) && zPH3DVolume( zShape3DPH(shape) ) > 0;
  zShape3DDestroy( shape );
  return result;
}

void assert_shape_to_ph(void)
{
  zShape3D shape;
  zVec3D c1, c2, ax, ay, az;
  int i, div;
  bool result[7];
  const int testnum = 100;

  for( i=0; i<7; i++ ) result[i] = true;
  for( i=0; i<testnum; i++ ){
    div = zRandI( 3, 32 );
    generate_frame_rand( &c1, &ax, &ay, &az );
    zVec3DCreate( &c2, zRandF(-3,3), zRandF(-3,3), zRandF(-3,3) );
    zShape3DBoxCreate( &shape, &c1, &ax, &ay, &az, zRandF(0.1,5), zRandF(0.1,5), zRandF(0.1,5) );
    if( !check_shape_to_ph( &shape ) ) result[0] = false;
    zShape3DSphereCreate( &shape, &c1, zRandF(0.1,5), div );
    if( !check_shape_to_ph( &shape ) ) result[1] = false;
    zShape3DEllipsCreate( &shape, &c1, &ax, &ay, &az, zRandF(0.1,5), zRandF(0.1,5), zRandF(0.1,5), div );
    if( !check_shape_to_ph( &shape ) ) result[2] = false;
    zShape3DCylCreate( &shape, &c1, &c2, zRandF(0.1,5), div );
    if( !check_shape_to_ph( &shape ) ) result[3] = false;
    zShape3DECylCreate( &shape, &c1, &c2, zRandF(0.1,5), zRandF(0.1,5), &ax, div );
    if( !check_shape_to_ph( &shape ) ) result[4] = false;
    zShape3DCapsuleCreate( &shape, &c1, &c2, zRandF(0.1,5), div );
    if( !check_shape_to_ph( &shape ) ) result[5] = false;
    zShape3DConeCreate( &shape, &c1, &c2, zRandF(0.1,5), div );
    if( !check_shape_to_ph( &shape ) ) result[6] = false;
  }
  zAssert( zShape3DToPH (box), result[0] );
  zAssert( zShape3DToPH (sphere), result[1] );
  zAssert( zShape3DToPH (ellipsoid), result[2] );
  zAssert( zShape3DToPH (cylinder), result[3] );
  zAssert( zShape3DToPH (elliptic cylinder), result[4] );
  zAssert( zShape3DToPH (capsule), result[5] );
  zAssert( zShape3DToPH (cone), result[6] );
}

void assert_shape_destroy(void)
{
  zShape3D shape;

  zShape3DInit( &shape );
  zShape3DDestroy( &shape );
  zAssert( zShape3DDestroy (initialized shape), shape.body == NULL );
  zShape3DBoxCreateAlign( &shape, ZVEC3DZERO, 1, 2, 3 );
  zShape3DDestroy( &shape );
  zShape3DDestroy( &shape );
  zAssert( zShape3DDestroy (twice), shape.body == NULL );
}

void assert_shape_xform_mismatch(void)
{
  zShape3D empty, box, sphere, ph1, ph2;
  zFrame3D frame;
  bool result;

  zFrame3DIdent( &frame );
  zShape3DInit( &empty );
  zShape3DBoxCreateAlign( &box, ZVEC3DZERO, 1, 2, 3 );
  zShape3DSphereCreate( &sphere, ZVEC3DZERO, 1, 0 );
  zShape3DPHAlloc( &ph1, 4, 0 );
  zShape3DPHAlloc( &ph2, 5, 0 );
  zEchoOff();
  result = !zShape3DXform( &box, &frame, &empty ) && !zShape3DXform( &empty, &frame, &box ) && !zShape3DXform( &box, &frame, NULL ) &&
    !zShape3DXform( &box, &frame, &sphere ) && !zShape3DXform( &ph1, &frame, &ph2 ) &&
    !zShape3DXformInv( &box, &frame, &empty ) && !zShape3DXformInv( &box, &frame, &sphere ) && !zShape3DXformInv( &ph1, &frame, &ph2 );
  zEchoOn();
  if( zShape3DXform( &box, &frame, &box ) != &box || zShape3DXformInv( &ph1, &frame, &ph1 ) != &ph1 ) result = false;
  zShape3DDestroy( &box );
  zShape3DDestroy( &sphere );
  zShape3DDestroy( &ph1 );
  zShape3DDestroy( &ph2 );
  zAssert( zShape3DXform + zShape3DXformInv (mismatch case), result );
}

void assert_shape_empty(void)
{
  zShape3D empty, shape;
  zVec3D p, cp;
  zMat3D inertia;
  bool result;

  zVec3DCreate( &p, 1, 2, 3 );
  zShape3DInit( &empty );
  zShape3DInit( &shape );
  result = zShape3DClosest( &empty, &p, &cp ) == HUGE_VAL && zShape3DDistFromPoint( &empty, &p ) == HUGE_VAL &&
    zShape3DSignedDistFromPoint( &empty, &p ) == HUGE_VAL && !zShape3DPointIsInside( &empty, &p, 0 ) &&
    zShape3DVolume( &empty ) == 0 && !zShape3DBarycenter( &empty, &cp ) && !zShape3DInertia( &empty, 1, &inertia );
  zEchoOff();
  if( zShape3DClone( &empty, &shape, NULL ) || zShape3DMirror( &empty, &shape, zX ) || zShape3DToPH( &empty ) ) result = false;
  zEchoOn();
  zAssert( zShape3D (empty shape), result );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_box_to_aabox();
  assert_shape_inertia();
  assert_shape_to_ph();
  assert_shape_destroy();
  assert_shape_xform_mismatch();
  assert_shape_empty();
  return 0;
}
