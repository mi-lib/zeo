#include <zeo/zeo_multishape3d.h>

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
  double tol;

  generate_box_rand( &box );
  zShape3DClone( &box, &ph, NULL );
  zShape3DToPH( &ph );
  zAssert( zShape3DVolume, zIsTiny( zShape3DVolume( &box ) - zShape3DVolume( &ph ) ) );

  zShape3DBaryInertia( &box, 1, &i );
  zShape3DBaryInertia( &ph, 1, &iph );
  tol = 1.0e-12 * zMat3DNorm( &i ); /* rounding errors are proportional to the magnitude of inertia */
  zMat3DSubDRC( &i, &iph );
  zAssert( zShape3DBaryInertia, zMat3DIsTol( &i, tol ) );
  zShape3DInertia( &box, 1, &i );
  zShape3DInertia( &ph, 1, &iph );
  tol = 1.0e-12 * zMat3DNorm( &i );
  zMat3DSubDRC( &i, &iph );
  zAssert( zShape3DInertia, zMat3DIsTol( &i, tol ) );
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
    zShape3DSignedClosest( &empty, &p, &cp ) == HUGE_VAL &&
    zShape3DSignedDistFromPoint( &empty, &p ) == HUGE_VAL && !zShape3DPointIsInside( &empty, &p, 0 ) &&
    zShape3DVolume( &empty ) == 0 && !zShape3DBarycenter( &empty, &cp ) && !zShape3DInertia( &empty, 1, &inertia );
  zEchoOff();
  if( zShape3DClone( &empty, &shape, NULL ) || zShape3DMirror( &empty, &shape, zX ) || zShape3DToPH( &empty ) ) result = false;
  zEchoOn();
  zAssert( zShape3D (empty shape), result );
}

/* create a shape of each type except polyhedron and NURBS */
bool create_shape_for_nurbs(zShape3D *shape, int type)
{
  zVec3D c1, c2, ax, ay, az;

  zVec3DCreate( &c1, zRandF(-1,1), zRandF(-1,1), zRandF(-1,1) );
  zVec3DCreate( &c2, c1.c.x+zRandF(0.5,1), c1.c.y+zRandF(-1,1), c1.c.z+zRandF(-1,1) );
  zVec3DSub( &c2, &c1, &az );
  zVec3DOrthonormalSpace( &az, &ax, &ay );
  switch( type ){
  case 0: return zShape3DBoxCreate( shape, &c1, &ax, &ay, &az, 1, 2, 3 ) != NULL;
  case 1: return zShape3DSphereCreate( shape, &c1, 1.2, 0 ) != NULL;
  case 2: return zShape3DEllipsCreate( shape, &c1, &ax, &ay, &az, 1, 1.5, 2, 0 ) != NULL;
  case 3: return zShape3DCylCreate( shape, &c1, &c2, 0.8, 0 ) != NULL;
  case 4: return zShape3DCapsuleCreate( shape, &c1, &c2, 0.8, 0 ) != NULL;
  case 5: return zShape3DCapsuleCreate( shape, &c1, &c1, 0.8, 0 ) != NULL; /* degenerate */
  case 6: return zShape3DECylCreate( shape, &c1, &c2, 0.8, 1.2, &ax, 0 ) != NULL;
  case 7: return zShape3DConeCreate( shape, &c1, &c2, 0.8, 0 ) != NULL;
  default: return false;
  }
}

/* mirrored shapes are converted to polyhedra without being turned inside out */
void assert_mirror_to_ph(void)
{
  zShape3D src, dest;
  zVec3D p, q;
  double v;
  int type, axis, i;
  bool result_dist = true, result_ph = true;

  for( type=0; type<8; type++ )
    for( axis=zX; axis<=zZ; axis++ ){
      zShape3DInit( &src );
      zShape3DInit( &dest );
      create_shape_for_nurbs( &src, type );
      zShape3DMirror( &src, &dest, (zAxis)axis );
      for( i=0; i<30; i++ ){
        zVec3DCreate( &p, zRandF(-4,4), zRandF(-4,4), zRandF(-4,4) );
        zVec3DCopy( &p, &q );
        q.e[axis] *= -1;
        if( fabs( zShape3DSignedDistFromPoint( &src, &p ) - zShape3DSignedDistFromPoint( &dest, &q ) ) > 1.0e-9 ) result_dist = false;
      }
      v = zShape3DVolume( &src );
      if( !zShape3DToPH( &src ) || !zShape3DToPH( &dest ) ||
          fabs( zShape3DVolume( &src ) - v ) > 0.1 * v || fabs( zShape3DVolume( &dest ) - v ) > 0.1 * v ) result_ph = false;
      zShape3DDestroy( &src );
      zShape3DDestroy( &dest );
    }
  zAssert( zShape3DMirror (signed distance), result_dist );
  zAssert( zShape3DMirror + zShape3DToPH, result_ph );
}

/* a capsule with coincident centers is a sphere */
void assert_capsule_sphere(void)
{
  zCapsule3D capsule;
  zSphere3D sphere;
  zMat3D i1, i2;
  zVec3D c, p, cp1, cp2;
  int i;
  bool result = true;

  zVec3DCreate( &c, 1, 2, 3 );
  zCapsule3DCreate( &capsule, &c, &c, 0.8, 0 );
  zSphere3DCreate( &sphere, &c, 0.8, 0 );
  for( i=0; i<100; i++ ){
    zVec3DCreate( &p, c.c.x+zRandF(-1,1), c.c.y+zRandF(-1,1), c.c.z+zRandF(-1,1) );
    if( fabs( zCapsule3DSignedDistFromPoint( &capsule, &p ) - zSphere3DSignedDistFromPoint( &sphere, &p ) ) > zTOL ||
        fabs( zCapsule3DDistFromPoint( &capsule, &p ) - zSphere3DDistFromPoint( &sphere, &p ) ) > zTOL ||
        fabs( zCapsule3DClosest( &capsule, &p, &cp1 ) - zSphere3DClosest( &sphere, &p, &cp2 ) ) > zTOL ||
        zVec3DDist( &cp1, &cp2 ) > zTOL ) result = false;
  }
  zCapsule3DBaryInertia( &capsule, 2, &i1 );
  zSphere3DBaryInertia( &sphere, 2, &i2 );
  zMat3DSubDRC( &i1, &i2 );
  zAssert( zCapsule3D (coincident centers), result && zMat3DIsTol( &i1, 1.0e-9 ) );
}

/* the signed distances to a shape are kept when it is converted to a NURBS surface */
void assert_to_nurbs(void)
{
  zShape3D src, shape, nurbs;
  zOpticalInfo optic;
  zVec3D p;
  double d, err, errmax = 0;
  int type, k, i, count = 0;
  bool result = true, result_empty;

  zOpticalInfoInit( &optic );
  for( type=0; type<8; type++ )
    for( k=0; k<4; k++ ){
      zShape3DInit( &src );
      zShape3DInit( &shape );
      zShape3DInit( &nurbs );
      create_shape_for_nurbs( &src, type );
      zNameSet( &src, "shape" );
      /* original and mirrored shapes */
      if( k % 2 == 0 ? !zShape3DClone( &src, &shape, NULL ) : !zShape3DMirror( &src, &shape, (zAxis)(k%3) ) ) result = false;
      if( k % 2 == 1 ) zNameSet( &shape, "shape" );
      zShape3DClone( &shape, &nurbs, &optic );
      if( zShape3DToNURBS( &nurbs ) != &nurbs || nurbs.com != &zeo_shape3d_nurbs_com ||
          strcmp( zNamePtr(&nurbs), "shape" ) != 0 || zShape3DOptic(&nurbs) != &optic ||
          zShape3DToNURBS( &nurbs ) != &nurbs ) result = false;
      for( i=0; i<30; i++ ){
        zVec3DCreate( &p, zRandF(-4,4), zRandF(-4,4), zRandF(-4,4) );
        d = zShape3DSignedDistFromPoint( &shape, &p );
        err = fabs( zShape3DSignedDistFromPoint( &nurbs, &p ) - d );
        if( err > errmax ) errmax = err;
        if( err > 1.0e-6 ){
          eprintf( "type %d mirror %d: %.10g / %.10g\n", type, k % 2, zShape3DSignedDistFromPoint( &nurbs, &p ), d );
          count++;
        }
      }
      zShape3DDestroy( &src );
      zShape3DDestroy( &shape );
      zShape3DDestroy( &nurbs );
    }
  if( count > 0 ) eprintf( "failure: %d, maximum error: %g\n", count, errmax );
  zAssert( zShape3DToNURBS, result && count == 0 );

  zShape3DInit( &shape );
  zEchoOff();
  result_empty = !zShape3DToNURBS( &shape );
  zEchoOn();
  zAssert( zShape3DToNURBS (empty shape), result_empty );
}

/* merge two boxes into a polyhedron. The second one is flipped if 'flip' is true. If 'share' is true,
 * the vertex 0 of the second one is identified with the vertex 6 of the first one. */
void create_two_boxes(zPH3D *ph, const zBox3D *box1, const zBox3D *box2, bool flip, bool share)
{
  zPH3D b[2];
  zVec3D *v[3];
  int i, j, k, l;

  zPH3DInit( &b[0] );
  zPH3DInit( &b[1] );
  zBox3DToPH( box1, &b[0] );
  zBox3DToPH( box2, &b[1] );
  zPH3DAlloc( ph, 16, 24 );
  for( k=0; k<2; k++ ){
    for( i=0; i<8; i++ )
      zVec3DCopy( zPH3DVert(&b[k],i), zPH3DVert(ph,8*k+i) );
    for( i=0; i<12; i++ ){
      for( j=0; j<3; j++ ){
        l = zPH3DFaceVert(&b[k],i,j) - zPH3DVertBuf(&b[k]);
        v[j] = zPH3DVert( ph, k == 1 ? ( share && l == 0 ? 6 : l + 8 ) : l );
      }
      if( k == 1 && flip )
        zTri3DCreateFlip( zPH3DFace(ph,12*k+i), v[0], v[1], v[2] );
      else
        zTri3DCreate( zPH3DFace(ph,12*k+i), v[0], v[1], v[2] );
    }
    zPH3DDestroy( &b[k] );
  }
}

double ph_area(const zPH3D *ph)
{
  double s = 0;
  int i;

  for( i=0; i<zPH3DFaceNum(ph); i++ )
    s += zTri3DArea( zPH3DFace(ph,i) );
  return s;
}

/* check if the NURBS surface converted from a polyhedron represents all the original faces */
bool check_ph_to_nurbs(const zPH3D *ph, int num_vert)
{
  zNURBS3D nurbs;
  zPH3D dest;
  zVec3D p, c;
  double d, s;
  int i, j;
  bool result;

  if( zPH3DToNURBS( ph, &nurbs ) != &nurbs ) return false;
  zPH3DInit( &dest );
  result = zNURBS3DToPH( &nurbs, &dest ) == &dest && zPH3DVertNum(&dest) == num_vert && zPH3DFaceNum(&dest) == zPH3DFaceNum(ph);
  s = ph_area( ph );
  if( fabs( ph_area( &dest ) - s ) > 1.0e-9 * s || fabs( zPH3DVolume(&dest) - zPH3DVolume(ph) ) > 1.0e-9 * s ) result = false;
  /* points on the NURBS surface are on faces, and vice versa */
  for( i=0; i<200; i++ ){
    zNURBS3DVec( &nurbs, zRandF(0,1), zRandF(zNURBS3DKnotS(&nurbs,1),zNURBS3DKnotE(&nurbs,1)), &p );
    for( d=HUGE_VAL, j=0; j<zPH3DFaceNum(ph); j++ )
      d = zMin( d, zTri3DClosest( zPH3DFace(ph,j), &p, &c ) );
    if( d > 1.0e-9 ) result = false;
  }
  for( i=0; i<zPH3DFaceNum(ph); i++ ){
    zTri3DBarycenter( zPH3DFace(ph,i), &p );
    for( d=HUGE_VAL, j=0; j<zPH3DFaceNum(&dest); j++ )
      if( zTri3DArea( zPH3DFace(&dest,j) ) > 1.0e-9 && zVec3DInnerProd( zPH3DFaceNorm(ph,i), zPH3DFaceNorm(&dest,j) ) > 0.99 )
        d = zMin( d, zTri3DClosest( zPH3DFace(&dest,j), &p, &c ) );
    if( d > 1.0e-9 ) result = false;
  }
  zPH3DDestroy( &dest );
  zNURBS3DDestroy( &nurbs );
  return result;
}

void assert_ph_to_nurbs(void)
{
  zPH3D ph;
  zBox3D box1, box2;
  zShape3D shape;
  zNURBS3D nurbs;
  zVec3D c, loop[4];
  int i, j, k;
  bool result = true;

  zVec3DZero( &c );
  zPH3DInit( &ph );
  /* convex polyhedra */
  for( i=0; i<8; i++ ){
    zShape3DInit( &shape );
    create_shape_for_nurbs( &shape, i );
    zShape3DToPH( &shape );
    if( !check_ph_to_nurbs( zShape3DPH(&shape), zShape3DVertNum(&shape) ) ) result = false;
    zShape3DDestroy( &shape );
  }
  /* a ring */
  zVec3DCreate( &loop[0], 2, 0, 0 );
  zVec3DCreate( &loop[1], 3, 0, 0 );
  zVec3DCreate( &loop[2], 3, 0, 1 );
  zVec3DCreate( &loop[3], 2, 0, 1 );
  zPH3DCreateTorus( &ph, loop, 4, 24, &c, ZVEC3DZ );
  if( !check_ph_to_nurbs( &ph, zPH3DVertNum(&ph) ) ) result = false;
  zPH3DDestroy( &ph );
  /* an open surface with isolated vertices */
  zPH3DAlloc( &ph, 30, 32 );
  for( i=0; i<30; i++ )
    zVec3DCreate( zPH3DVert(&ph,i), i%5, i/5, 0.1*(i%3) );
  for( k=0, i=0; i<4; i++ )
    for( j=0; j<4; j++ ){
      zTri3DCreate( zPH3DFace(&ph,k++), zPH3DVert(&ph,5*i+j), zPH3DVert(&ph,5*i+j+1), zPH3DVert(&ph,5*i+j+6) );
      zTri3DCreate( zPH3DFace(&ph,k++), zPH3DVert(&ph,5*i+j), zPH3DVert(&ph,5*i+j+6), zPH3DVert(&ph,5*i+j+5) );
    }
  if( !check_ph_to_nurbs( &ph, 25 ) ) result = false;
  zPH3DDestroy( &ph );
  /* two boxes that share only a vertex */
  zBox3DCreateAlign( &box1, &c, 1, 1, 1 );
  zBox3DVert( &box1, 6, &loop[0] );
  zBox3DVert( &box1, 0, &loop[1] );
  zVec3DSub( &loop[0], &loop[1], &c );
  zBox3DCreateAlign( &box2, &c, 1, 1, 1 );
  create_two_boxes( &ph, &box1, &box2, false, true );
  if( !check_ph_to_nurbs( &ph, 15 ) ) result = false;
  zPH3DDestroy( &ph );
  zAssert( zPH3DToNURBS, result );

  /* polyhedra that cannot be converted */
  zEchoOff();
  result = !zPH3DToNURBS( &ph, &nurbs ) && zNURBS3DCPNum(&nurbs,0) == 0; /* empty */
  create_two_boxes( &ph, &box1, &box2, false, false ); /* duplicate vertices */
  if( zPH3DToNURBS( &ph, &nurbs ) || zNURBS3DCPNum(&nurbs,0) != 0 ) result = false;
  zPH3DDestroy( &ph );
  zVec3DZero( &c );
  zBox3DCreateAlign( &box2, &c, 3, 3, 3 );
  zShape3DPHAlloc( &shape, 0, 0 );
  create_two_boxes( zShape3DPH(&shape), &box2, &box1, true, false ); /* a cavity */
  if( zShape3DToNURBS( &shape ) || shape.com != &zeo_shape3d_ph_com || zShape3DFaceNum(&shape) != 24 ) result = false;
  zEchoOn();
  zShape3DDestroy( &shape );
  zShape3DInit( &shape );
  create_shape_for_nurbs( &shape, 0 );
  zShape3DToPH( &shape );
  if( zShape3DToNURBS( &shape ) != &shape || shape.com != &zeo_shape3d_nurbs_com ) result = false;
  zShape3DDestroy( &shape );
  zAssert( zPH3DToNURBS + zShape3DToNURBS (disconnected polyhedra), result );
}

void assert_contigvert(void)
{
  zMultiShape3D ms;
  zShape3DList list;
  zShape3D shape;
  zPH3D ph;
  zVec3D p, cp, ans;
  const zVec3D *v;
  double d;
  int i;
  bool result, result_list, result_ms;

  zVec3DCreate( &p, 3.1, 0.1, 5 );
  /* empty sets */
  zPH3DInit( &ph );
  zShape3DInit( &shape );
  d = 0; result = !zPH3DContigVert( &ph, &p, &d ) && d == HUGE_VAL && !zPH3DContigVert( &ph, &p, NULL );
  d = 0; result = result && !zShape3DContigVert( &shape, &p, &d ) && d == HUGE_VAL && !zShape3DContigVert( &shape, &p, NULL );
  zListInit( &list );
  d = 0; result_list = !zShape3DListContigVert( &list, &p, &d ) && d == HUGE_VAL && zShape3DListClosest( &list, &p, &cp ) == HUGE_VAL;
  zMultiShape3DInit( &ms );
  d = 0; result_ms = !zMultiShape3DContigVert( &ms, &p, &d ) && d == HUGE_VAL && zMultiShape3DClosest( &ms, &p, &cp ) == HUGE_VAL;
  /* no polyhedra */
  zMultiShape3DAllocShapeArray( &ms, 4 );
  for( i=0; i<4; i++ ){
    zVec3DCreate( &cp, 3*i, 0, 0 );
    if( i == 1 ) zShape3DSphereCreate( zMultiShape3DShape(&ms,i), &cp, 1, 8 );
    else zShape3DBoxCreateAlign( zMultiShape3DShape(&ms,i), &cp, 2, 2, 2 );
    zShape3DListPush( &list, zMultiShape3DShape(&ms,i) );
    d = 0; if( zShape3DContigVert( zMultiShape3DShape(&ms,i), &p, &d ) || d != HUGE_VAL ) result = false;
  }
  d = 0; if( zShape3DListContigVert( &list, &p, &d ) || d != HUGE_VAL ) result_list = false;
  d = 0; if( zMultiShape3DContigVert( &ms, &p, &d ) || d != HUGE_VAL ) result_ms = false;
  /* polyhedra mixed with other shapes */
  zShape3DToPH( zMultiShape3DShape(&ms,2) );
  zShape3DToPH( zMultiShape3DShape(&ms,3) );
  zVec3DCreate( &ans, 5, 1, 1 );
  if( !( v = zShape3DContigVert( zMultiShape3DShape(&ms,2), &p, &d ) ) || !zVec3DEqual( v, &ans ) || !zIsTiny( d - zVec3DDist(&p,&ans) ) ) result = false;
  d = 0; if( zShape3DListContigVert( &list, &p, &d ) != v || !zIsTiny( d - zVec3DDist(&p,&ans) ) || zShape3DListContigVert( &list, &p, NULL ) != v ) result_list = false;
  d = 0; if( zMultiShape3DContigVert( &ms, &p, &d ) != v || !zIsTiny( d - zVec3DDist(&p,&ans) ) || zMultiShape3DContigVert( &ms, &p, NULL ) != v ) result_ms = false;
  zVec3DCreate( &p, 6, 0, 3 );
  zVec3DCreate( &ans, 6, 0, 1 );
  if( !zIsTiny( zShape3DListClosest( &list, &p, &cp ) - 2 ) || !zVec3DEqual( &cp, &ans ) ) result_list = false;
  if( !zIsTiny( zMultiShape3DClosest( &ms, &p, &cp ) - 2 ) || !zVec3DEqual( &cp, &ans ) ) result_ms = false;
  zShape3DListDestroy( &list );
  zMultiShape3DDestroy( &ms );
  zAssert( zShape3DContigVert, result );
  zAssert( zShape3DListContigVert + zShape3DListClosest, result_list );
  zAssert( zMultiShape3DContigVert + zMultiShape3DClosest, result_ms );
}

void assert_multishape_clone(void)
{
  zMultiShape3D org, *cln;
  zOpticalInfo optic;
  zVec3D center;
  char name[BUFSIZ];
  int i;
  bool result, result_failure;

  strcpy( name, "external" );
  zOpticalInfoCreateSimple( &optic, 0, 0, 1, name );
  zMultiShape3DInit( &org );
  zMultiShape3DAllocOpticArray( &org, 2 );
  zMultiShape3DAllocShapeArray( &org, 4 );
  for( i=0; i<2; i++ ){
    sprintf( name, "optic%d", i );
    zOpticalInfoCreateSimple( zMultiShape3DOptic(&org,i), i, 0, 0, name );
  }
  for( i=0; i<4; i++ ){
    zVec3DCreate( &center, 3*i, 0, 0 );
    zShape3DSphereCreate( zMultiShape3DShape(&org,i), &center, 1, 8 );
    sprintf( name, "shape%d", i );
    zNameSet( zMultiShape3DShape(&org,i), name );
  }
  zShape3DSetOptic( zMultiShape3DShape(&org,0), zMultiShape3DOptic(&org,1) );
  zShape3DSetOptic( zMultiShape3DShape(&org,1), zMultiShape3DOptic(&org,0) );
  zShape3DSetOptic( zMultiShape3DShape(&org,2), NULL );
  zShape3DSetOptic( zMultiShape3DShape(&org,3), &optic ); /* optical information out of the multiple shapes */
  if( ( result = ( cln = zMultiShape3DClone( &org ) ) != NULL ) ){
    result = zMultiShape3DOpticNum(cln) == 2 && zMultiShape3DShapeNum(cln) == 4 &&
      zMultiShape3DOpticBuf(cln) != zMultiShape3DOpticBuf(&org) &&
      zShape3DOptic(zMultiShape3DShape(cln,0)) == zMultiShape3DOptic(cln,1) &&
      zShape3DOptic(zMultiShape3DShape(cln,1)) == zMultiShape3DOptic(cln,0) &&
      !zShape3DOptic(zMultiShape3DShape(cln,2)) &&
      zShape3DOptic(zMultiShape3DShape(cln,3)) == &optic;
    for( i=0; i<2; i++ )
      if( strcmp( zName(zMultiShape3DOptic(cln,i)), zName(zMultiShape3DOptic(&org,i)) ) != 0 ||
          zMultiShape3DOptic(cln,i)->diffuse.r != zMultiShape3DOptic(&org,i)->diffuse.r ) result = false;
    for( i=0; i<4; i++ )
      if( strcmp( zName(zMultiShape3DShape(cln,i)), zName(zMultiShape3DShape(&org,i)) ) != 0 ) result = false;
    zMultiShape3DDestroy( cln );
    free( cln );
  }
  /* an empty shape cannot be cloned */
  zShape3DDestroy( zMultiShape3DShape(&org,2) );
  zEchoOff();
  result_failure = zMultiShape3DClone( &org ) == NULL;
  zEchoOn();
  zMultiShape3DDestroy( &org );
  zOpticalInfoDestroy( &optic );
  zAssert( zMultiShape3DClone (optical information), result );
  zAssert( zMultiShape3DClone (failure), result_failure );
}

/* check if spheres fill a shape by a specified ratio, and stick out of it within a depth. */
bool check_fill_sphere(const zShape3D *shape, const zSphere3DList *list, const zVec3D *center, double range, double fillratio, double depth)
{
  zSphere3DListCell *cp;
  zVec3D p;
  int i, n = 0, filled = 0;

  zListForEach( list, cp )
    if( zShape3DSignedDistFromPoint( shape, zSphere3DCenter(&cp->data) ) + zSphere3DRadius(&cp->data) > depth ) return false;
  for( i=0; i<10000; i++ ){
    zVec3DCreate( &p, zRandF(-range,range), zRandF(-range,range), zRandF(-range,range) );
    zVec3DAddDRC( &p, center );
    if( !zShape3DPointIsInside( shape, &p, zTOL ) ) continue;
    n++;
    zListForEach( list, cp )
      if( zSphere3DPointIsInside( &cp->data, &p, zTOL ) ){
        filled++;
        break;
      }
  }
  return n > 0 && filled > fillratio * n;
}

void assert_fill_sphere(void)
{
  zShape3D shape[8];
  zSphere3DList list;
  zVec3D center, bottom, top, ax, ay, az;
  double volume;
  int i, n;
  bool result = true, result_ph, result_default;

  generate_frame_rand( &center, &ax, &ay, &az );
  zVec3DCat( &center,-0.8, &az, &bottom );
  zVec3DCat( &center, 0.8, &az, &top );
  zShape3DBoxCreate( &shape[0], &center, &ax, &ay, &az, 1, 1.2, 1.6 );
  zShape3DEllipsCreate( &shape[1], &center, &ax, &ay, &az, 0.6, 0.7, 1, 0 );
  zShape3DCylCreate( &shape[2], &bottom, &top, 0.5, 0 );
  zShape3DECylCreate( &shape[3], &bottom, &top, 0.5, 0.7, &ax, 0 );
  zShape3DCapsuleCreate( &shape[4], &bottom, &top, 0.5, 0 );
  zShape3DConeCreate( &shape[5], &bottom, &top, 0.7, 0 );
  zShape3DEllipsCreate( &shape[6], &center, &ax, &ay, &az, 0.6, 0.7, 1, 0 );
  zShape3DToNURBS( &shape[6] );
  zShape3DBoxCreate( &shape[7], &center, &ax, &ay, &az, 1, 1.2, 1.6 );
  zShape3DToPH( &shape[7] );
  zEchoOff();
  for( i=0; i<8; i++ ){
    volume = zShape3DVolume( &shape[i] );
    n = zShape3DFillSphere( &shape[i], 0.8, 0.1, &list );
    /* half of the longest side of the bounding box is less than 1.5 */
    if( n < 1 || n != zListSize(&list) || !check_fill_sphere( &shape[i], &list, &center, 1.5, 0.7, 0.15 ) ||
        zShape3DVolume( &shape[i] ) != volume ){
      eprintf( "failed to fill %s\n", shape[i].com->typestr );
      result = false;
    }
    zSphere3DListDestroy( &list );
  }
  n = zShape3DFillSphere( &shape[7], 0.8, 0.1, &list );
  zSphere3DListDestroy( &list );
  result_ph = n == zPH3DFillSphere( zShape3DPH(&shape[7]), 0.8, 0.1, &list );
  zSphere3DListDestroy( &list );
  n = zShape3DFillSphereDefault( &shape[0], &list );
  zSphere3DListDestroy( &list );
  result_default = n == zShape3DFillSphere( &shape[0], ZEO_FILL_SPHERE_RATIO_DEFAULT, ZEO_FILL_SPHERE_TOL_DEFAULT, &list );
  zSphere3DListDestroy( &list );
  zEchoOn();
  for( i=0; i<8; i++ ) zShape3DDestroy( &shape[i] );
  zAssert( zShape3DFillSphere, result );
  zAssert( zShape3DFillSphere (polyhedron), result_ph );
  zAssert( zShape3DFillSphereDefault, result_default );
}

void assert_fill_sphere_special(void)
{
  zShape3D shape;
  zSphere3DList list;
  zSphere3D *sphere;
  zVec3D center;
  bool result_sphere, result_invalid = true;

  zVec3DCreate( &center, 1, 2, 3 );
  zShape3DSphereCreate( &shape, &center, 0.5, 12 );
  result_sphere = zShape3DFillSphere( &shape, 0.9, 0.05, &list ) == 1 && zListSize(&list) == 1;
  if( result_sphere ){
    sphere = &zListHead(&list)->data;
    result_sphere = zVec3DMatch( zSphere3DCenter(sphere), &center ) && zSphere3DRadius(sphere) == 0.5 && zSphere3DDiv(sphere) == 12;
  }
  zSphere3DListDestroy( &list );
  zEchoOff();
  if( zShape3DFillSphere( &shape, 0, 0.05, &list ) != 0 || !zListIsEmpty(&list) ) result_invalid = false;
  if( zShape3DFillSphere( &shape, 1.1, 0.05, &list ) != 0 || !zListIsEmpty(&list) ) result_invalid = false;
  zSphere3DSetRadius( zShape3DSphere(&shape), 0 );
  if( zShape3DFillSphere( &shape, 0.9, 0.05, &list ) != 0 || !zListIsEmpty(&list) ) result_invalid = false;
  zShape3DDestroy( &shape );
  if( zShape3DFillSphere( &shape, 0.9, 0.05, &list ) != 0 || !zListIsEmpty(&list) ) result_invalid = false;
  zShape3DBoxCreate( &shape, &center, ZVEC3DX, ZVEC3DY, ZVEC3DZ, 1, 1, 0 );
  if( zShape3DFillSphere( &shape, 0.9, 0.05, &list ) != 0 || !zListIsEmpty(&list) ) result_invalid = false;
  if( zShape3DFillSphere( &shape, 0, 0.05, &list ) != 0 || !zListIsEmpty(&list) ) result_invalid = false;
  zShape3DDestroy( &shape );
  zEchoOn();
  zAssert( zShape3DFillSphere (sphere), result_sphere );
  zAssert( zShape3DFillSphere (invalid cases), result_invalid );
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
  assert_mirror_to_ph();
  assert_capsule_sphere();
  assert_to_nurbs();
  assert_ph_to_nurbs();
  assert_contigvert();
  assert_fill_sphere();
  assert_fill_sphere_special();
  assert_multishape_clone();
  return 0;
}
