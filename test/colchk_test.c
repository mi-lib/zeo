#include <zeo/zeo_col.h>
#include <zeo/zeo_brep.h>
#include <zeo/zeo_shape3d.h>

#define N 1000

void assert_intersect_plane(void)
{
  zPlane3D plane1, plane2;
  zVec3D p1, p2, d1, d2, origin;
  zLine3D line;
  double tol;
  int i;
  bool result = true;

  for( i=0; i<N; i++ ){
    zVec3DCreate( &p1, zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
    zVec3DCreate( &d1, zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
    zPlane3DCreate( &plane1, &p1, &d1 );
    zVec3DCreate( &p2, zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
    zVec3DCreate( &d2, zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
    zPlane3DCreate( &plane2, &p2, &d2 );
    zIntersectPlane3D( &plane1, &plane2, &origin, &line );
    tol = zTOL * ( 1 + zVec3DNorm(&origin) );
    if( !zPlane3DPointIsOn( &plane1, zLine3DOrg(&line), tol ) ||
        !zPlane3DPointIsOn( &plane2, zLine3DOrg(&line), tol ) ||
        !zIsTiny( zVec3DInnerProd( zPlane3DNorm(&plane1), zLine3DDir(&line) ) ) ||
        !zIsTiny( zVec3DInnerProd( zPlane3DNorm(&plane2), zLine3DDir(&line) ) ) ) result = false;
  }
  zAssert( zIntersectPlane3D (random case), result );

  zVec3DCreate( &p1, 0, 0, 0 );
  zVec3DCreate( &d1, 0, 0, 1 );
  zPlane3DCreate( &plane1, &p1, &d1 );
  zVec3DCreate( &p2, 1, 1, 0 );
  zVec3DCreate( &d2, 0, 0, 1 );
  zPlane3DCreate( &plane2, &p2, &d2 );
  zAssert( zIntersectPlane3D (identical case), zIntersectPlane3D( &plane1, &plane2, &origin, &line ) == -1 );
  zVec3DCreate( &p2, 1, 1, 1 );
  zPlane3DCreate( &plane2, &p2, &d2 );
  zAssert( zIntersectPlane3D (parallel case), zIntersectPlane3D( &plane1, &plane2, &origin, &line ) == 0 );
}

/* a box [lo,hi] rotated by r, translated by offset and scaled by scale. */
void create_box_ph(zPH3D *ph, zVec3D *lo, zVec3D *hi, zMat3D *r, double offset, double scale)
{
  zVec3D v[8];
  zVec3DData data;
  int i;

  for( i=0; i<8; i++ ){
    zVec3DCreate( &v[i], i & 1 ? hi->c.x : lo->c.x, i & 2 ? hi->c.y : lo->c.y, i & 4 ? hi->c.z : lo->c.z );
    zMulMat3DVec3DDRC( r, &v[i] );
    zVec3DCreate( &v[i], ( v[i].c.x + offset ) * scale, ( v[i].c.y - offset ) * scale, ( v[i].c.z + offset ) * scale );
  }
  zVec3DDataAssignArrayDirect( &data, v, 8 );
  zVec3DDataConvexHull( &data, ph );
  zVec3DDataDestroy( &data );
}

/* a flat rectangle [x0,x1]x[y0,y1] on the plane z=z0 (in the zx-plane y=z0 if zx is true), which is
 * rotated, translated and scaled in the same way with create_box_ph(). */
void create_rect_ph(zPH3D *ph, double x0, double y0, double x1, double y1, double z0, bool zx, zMat3D *r, double offset, double scale)
{
  zVec3D v[4];
  zVec3DData data;
  int i;

  for( i=0; i<4; i++ ){
    if( zx )
      zVec3DCreate( &v[i], i & 1 ? x1 : x0, z0, i & 2 ? y1 : y0 );
    else
      zVec3DCreate( &v[i], i & 1 ? x1 : x0, i & 2 ? y1 : y0, z0 );
    zMulMat3DVec3DDRC( r, &v[i] );
    zVec3DCreate( &v[i], ( v[i].c.x + offset ) * scale, ( v[i].c.y - offset ) * scale, ( v[i].c.z + offset ) * scale );
  }
  zVec3DDataAssignArrayDirect( &data, v, 4 );
  zVec3DDataConvexHull( &data, ph );
  zVec3DDataDestroy( &data );
}

/* volume of a polyhedron, which is translated to the origin to avoid cancellation. */
double volume_ph(zPH3D *ph)
{
  zVec3D o;
  int i;

  zVec3DCopy( zPH3DVert(ph,0), &o );
  for( i=0; i<zPH3DVertNum(ph); i++ ) zVec3DSubDRC( zPH3DVert(ph,i), &o );
  return zPH3DVolume( ph );
}

/* intersection of a unit box and the one shifted, which are rotated, translated and scaled. The
 * volume of the intersection is the product of the overlaps along the axes. The cases of thin
 * intersections, shared face planes, identical boxes and touching boxes are tested. */
void assert_intersect_ph_box(void)
{
  zPH3D ph1, ph2, ph;
  zVec3D lo, hi, lo2, hi2, shift;
  zMat3D r;
  double scale, offset, v, v_expected;
  int i, k;
  bool result[5];

  zVec3DCreate( &lo, 0, 0, 0 );
  zVec3DCreate( &hi, 1, 1, 1 );
  for( k=0; k<5; k++ ){
    result[k] = true;
    for( i=0; i<N/10; i++ ){
      scale = pow( 10, zRandF(-6,6) );
      offset = i % 2 ? 1.0e3 : 0;
      zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
      zVec3DCreate( &shift, zRandF(-0.5,0.5), zRandF(-0.5,0.5), zRandF(-0.5,0.5) );
      switch( k ){
      case 1: shift.c.x = 1 - pow( 10, zRandF(-9,-3) ); break;
      case 2: shift.c.y = 0; break;
      case 3: zVec3DZero( &shift ); break;
      case 4: shift.c.x = 1; break;
      default: ;
      }
      zVec3DAdd( &lo, &shift, &lo2 );
      zVec3DAdd( &hi, &shift, &hi2 );
      create_box_ph( &ph1, &lo, &hi, &r, offset, scale );
      create_box_ph( &ph2, &lo2, &hi2, &r, offset, scale );
      v_expected = ( 1 - fabs( shift.c.x ) ) * ( 1 - fabs( shift.c.y ) ) * ( 1 - fabs( shift.c.z ) );
      if( !zIntersectPH3D( &ph1, &ph2, &ph ) ){
        if( k != 4 ) result[k] = false;
      } else{
        v = volume_ph( &ph ) / ( scale * scale * scale );
        /* the error is proportional to the rounding errors of the coordinates of the vertices */
        if( k == 4 || fabs( v - v_expected ) > 1.0e-12 * ( 1 + offset ) ) result[k] = false;
        zPH3DDestroy( &ph );
      }
      zPH3DDestroy( &ph1 );
      zPH3DDestroy( &ph2 );
    }
  }
  zAssert( zIntersectPH3D (boxes), result[0] );
  zAssert( zIntersectPH3D (thin intersection of boxes), result[1] );
  zAssert( zIntersectPH3D (boxes with shared face planes), result[2] );
  zAssert( zIntersectPH3D (identical boxes), result[3] );
  zAssert( zIntersectPH3D (touching boxes), result[4] );
}

/* intersection of random convex polyhedra compared with that computed by the boundary representation.
 * The tolerance of the volume is loose, since the vertices computed from three nearly coplanar planes
 * have errors up to about 1e-7 in rare cases. */
/* status of the intersection of a unit box and the one shifted, which are rotated, translated and
 * scaled. The boxes overlap, touch each other at a face, an edge or a vertex, or are apart. */
void assert_intersect_ph_status(void)
{
  zPH3D ph1, ph2, ph;
  zVec3D lo, hi, lo2, hi2, shift;
  zMat3D r;
  double scale, offset;
  int i, k;
  zIntersectStatus status, expected;
  bool result[6];
  int fail[6];

  zVec3DCreate( &lo, 0, 0, 0 );
  zVec3DCreate( &hi, 1, 1, 1 );
  for( k=0; k<6; k++ ){
    result[k] = true;
    fail[k] = 0;
    for( i=0; i<N; i++ ){
      scale = pow( 10, zRandF(-6,6) );
      offset = i % 2 ? 1.0e3 : 0;
      zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
      zVec3DCreate( &shift, zRandF(-0.9,0.9), zRandF(-0.9,0.9), zRandF(-0.9,0.9) );
      expected = ZEO_INTERSECT_DEGENERATE;
      switch( k ){
      case 0: expected = ZEO_INTERSECT_SOLID; break;
      case 1: shift.c.x = 1; break;
      case 2: shift.c.x = 1; shift.c.y = -1; break;
      case 3: zVec3DCreate( &shift, 1, -1, 1 ); break;
      case 4: shift.c.x = 1 + zRandF(1.0e-3,1); expected = ZEO_INTERSECT_EMPTY; break;
      case 5: shift.c.x = 1 + zRandF(1.0e-3,1); shift.c.y = 1 + zRandF(1.0e-3,1); expected = ZEO_INTERSECT_EMPTY; break;
      default: ;
      }
      zVec3DAdd( &lo, &shift, &lo2 );
      zVec3DAdd( &hi, &shift, &hi2 );
      create_box_ph( &ph1, &lo, &hi, &r, offset, scale );
      create_box_ph( &ph2, &lo2, &hi2, &r, offset, scale );
      status = i % 4 < 2 ? zIntersectPH3DStatus( &ph1, &ph2, &ph ) : zIntersectPH3DStatus( &ph2, &ph1, &ph );
      if( status != expected ||
          ( status != ZEO_INTERSECT_SOLID && ( zPH3DVertNum(&ph) != 0 || zPH3DFaceNum(&ph) != 0 ) ) ){
        result[k] = false;
        fail[k]++;
      }
      zPH3DDestroy( &ph );
      zPH3DDestroy( &ph1 );
      zPH3DDestroy( &ph2 );
    }
  }
  for( k=0; k<6; k++ ) if( fail[k] > 0 ) eprintf( "case %d: %d failures\n", k, fail[k] );
  zAssert( zIntersectPH3DStatus (overlapping boxes), result[0] );
  zAssert( zIntersectPH3DStatus (boxes touching at a face), result[1] );
  zAssert( zIntersectPH3DStatus (boxes touching at an edge), result[2] );
  zAssert( zIntersectPH3DStatus (boxes touching at a vertex), result[3] );
  zAssert( zIntersectPH3DStatus (separated boxes), result[4] );
  zAssert( zIntersectPH3DStatus (separated boxes along two axes), result[5] );
}

/* flat polyhedra (rectangles) against a box and against each other. */
void assert_intersect_ph_flat(void)
{
  zPH3D ph1, ph2, ph;
  zVec3D lo, hi;
  zMat3D r;
  double scale, offset, d;
  int i, k;
  zIntersectStatus status, expected;
  bool result[10];
  int fail[10];

  zVec3DCreate( &lo, -1, -1, -1 );
  zVec3DCreate( &hi, 1, 1, 1 );
  for( k=0; k<10; k++ ){
    result[k] = true;
    fail[k] = 0;
    for( i=0; i<N; i++ ){
      scale = pow( 10, zRandF(-6,6) );
      offset = i % 2 ? 1.0e3 : 0;
      zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
      d = zRandF(1.0e-3,1);
      expected = ZEO_INTERSECT_DEGENERATE;
      switch( k ){
      case 0: /* a rectangle across a box */
        create_box_ph( &ph1, &lo, &hi, &r, offset, scale );
        create_rect_ph( &ph2, -0.5, -0.5, 1.5, 1.5, zRandF(-0.9,0.9), false, &r, offset, scale );
        break;
      case 1: /* a rectangle on a face of a box */
        create_box_ph( &ph1, &lo, &hi, &r, offset, scale );
        create_rect_ph( &ph2, -0.5, -0.5, 1.5, 1.5, 1, false, &r, offset, scale );
        break;
      case 2: /* a rectangle beside a box on a plane across it */
        create_box_ph( &ph1, &lo, &hi, &r, offset, scale );
        create_rect_ph( &ph2, 1+d, -0.5, 2+d, 0.5, 0, false, &r, offset, scale );
        expected = ZEO_INTERSECT_EMPTY;
        break;
      case 3: /* a rectangle above a box */
        create_box_ph( &ph1, &lo, &hi, &r, offset, scale );
        create_rect_ph( &ph2, -0.5, -0.5, 1.5, 1.5, 1+d, false, &r, offset, scale );
        expected = ZEO_INTERSECT_EMPTY;
        break;
      case 4: /* coplanar rectangles overlapping */
        create_rect_ph( &ph1, -1, -1, 1, 1, 0, false, &r, offset, scale );
        create_rect_ph( &ph2, -0.5, -0.5, 1.5, 1.5, 0, false, &r, offset, scale );
        break;
      case 5: /* identical rectangles */
        create_rect_ph( &ph1, -1, -1, 1, 1, 0, false, &r, offset, scale );
        create_rect_ph( &ph2, -1, -1, 1, 1, 0, false, &r, offset, scale );
        break;
      case 6: /* perpendicular rectangles crossing each other */
        create_rect_ph( &ph1, -1, -1, 1, 1, 0, false, &r, offset, scale );
        create_rect_ph( &ph2, -0.5, -0.5, 1.5, 1.5, zRandF(-0.9,0.9), true, &r, offset, scale );
        break;
      case 7: /* coplanar rectangles apart */
        create_rect_ph( &ph1, -1, -1, 1, 1, 0, false, &r, offset, scale );
        create_rect_ph( &ph2, 1+d, -1, 2+d, 1, 0, false, &r, offset, scale );
        expected = ZEO_INTERSECT_EMPTY;
        break;
      case 8: /* parallel rectangles apart */
        create_rect_ph( &ph1, -1, -1, 1, 1, 0, false, &r, offset, scale );
        create_rect_ph( &ph2, -0.5, -0.5, 1.5, 1.5, d, false, &r, offset, scale );
        expected = ZEO_INTERSECT_EMPTY;
        break;
      case 9: /* perpendicular rectangles apart */
        create_rect_ph( &ph1, -1, -1, 1, 1, 0, false, &r, offset, scale );
        create_rect_ph( &ph2, 1+d, -0.5, 2+d, 0.5, 0, true, &r, offset, scale );
        expected = ZEO_INTERSECT_EMPTY;
        break;
      default: ;
      }
      status = i % 4 < 2 ? zIntersectPH3DStatus( &ph1, &ph2, &ph ) : zIntersectPH3DStatus( &ph2, &ph1, &ph );
      if( status != expected || zPH3DVertNum(&ph) != 0 || zPH3DFaceNum(&ph) != 0 ){
        result[k] = false;
        fail[k]++;
      }
      zPH3DDestroy( &ph );
      zPH3DDestroy( &ph1 );
      zPH3DDestroy( &ph2 );
    }
  }
  for( k=0; k<10; k++ ) if( fail[k] > 0 ) eprintf( "case %d: %d failures\n", k, fail[k] );
  zAssert( zIntersectPH3DStatus (rectangle across a box), result[0] );
  zAssert( zIntersectPH3DStatus (rectangle on a face of a box), result[1] );
  zAssert( zIntersectPH3DStatus (rectangle beside a box), result[2] );
  zAssert( zIntersectPH3DStatus (rectangle above a box), result[3] );
  zAssert( zIntersectPH3DStatus (coplanar rectangles overlapping), result[4] );
  zAssert( zIntersectPH3DStatus (identical rectangles), result[5] );
  zAssert( zIntersectPH3DStatus (perpendicular rectangles crossing), result[6] );
  zAssert( zIntersectPH3DStatus (coplanar rectangles apart), result[7] );
  zAssert( zIntersectPH3DStatus (parallel rectangles apart), result[8] );
  zAssert( zIntersectPH3DStatus (perpendicular rectangles apart), result[9] );
}

/* a thin box crossing a box. */
void assert_intersect_ph_thin(void)
{
  zPH3D ph1, ph2, ph;
  zVec3D lo, hi, lo2, hi2;
  zMat3D r;
  double scale, offset, h, v;
  int i, fail = 0;

  zVec3DCreate( &lo, -1, -1, -1 );
  zVec3DCreate( &hi, 1, 1, 1 );
  for( i=0; i<N; i++ ){
    scale = pow( 10, zRandF(-6,6) );
    offset = i % 2 ? 1.0e3 : 0;
    h = pow( 10, zRandF(-3,-1) );
    zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
    zVec3DCreate( &lo2, -0.5, -0.5, zRandF(-0.9,0.9) );
    zVec3DCreate( &hi2, 1.5, 1.5, lo2.c.z + h );
    create_box_ph( &ph1, &lo, &hi, &r, offset, scale );
    create_box_ph( &ph2, &lo2, &hi2, &r, offset, scale );
    if( !zIntersectPH3D( &ph1, &ph2, &ph ) ) fail++;
    else{
      v = volume_ph( &ph ) / ( scale*scale*scale );
      if( fabs( v - 2.25*h ) > 1.0e-6 * 2.25*h ) fail++;
    }
    zPH3DDestroy( &ph );
    zPH3DDestroy( &ph1 );
    zPH3DDestroy( &ph2 );
  }
  if( fail > 0 ) eprintf( "%d failures\n", fail );
  zAssert( zIntersectPH3D (thin box crossing a box), fail == 0 );
}

/* a thin box slightly tilted relative to a box. Nearly parallel faces make the linear programming
 * problem to find the base point ill-conditioned. */
void assert_intersect_ph_tilt(void)
{
  /* offset, thickness, orientation (z-y-x Euler angles), tilt (angle-axis vector), height */
  double val[][9] = {
    { 1.255, 0.03988, 1.718, -1.444, -2.112, 2.419e-12, -2.537e-11, 2.65e-11, 0.2843 },
    { 1.475, 0.002773, -0.9531, 2.279, 2.802, 5.665e-09, -3.426e-09, 6.958e-09, -0.228 },
    { 21.64, 0.1925, 1.973, -1.071, -0.834, -6.687e-11, 2.796e-09, -3.308e-10, -0.8395 },
    { 1.188, 0.05095, 2.572, -1.507, -1.061, -5.642e-10, 1.361e-09, 7.641e-10, -0.4386 },
    { 315.2, 0.006478, -2.12, -0.2661, 1.711, -1.562e-11, 1.593e-12, 5.784e-12, -0.07906 },
    { 12.53, 0.2773, 1.217, -1.559, -1.631, 8.365e-13, 3.985e-12, 2.405e-12, -0.8614 },
  };
  zPH3D ph1, ph2, ph;
  zVec3D lo, hi, lo2, hi2, aa;
  zMat3D r, dr, r2;
  int i, fail = 0;

  zVec3DCreate( &lo, -1, -1, -1 );
  zVec3DCreate( &hi, 1, 1, 1 );
  for( i=0; i<(int)( sizeof(val) / sizeof(val[0]) ); i++ ){
    zMat3DFromZYX( &r, val[i][2], val[i][3], val[i][4] );
    zVec3DCreate( &aa, val[i][5], val[i][6], val[i][7] );
    zMat3DFromAA( &dr, &aa );
    zMulMat3DMat3D( &r, &dr, &r2 );
    zVec3DCreate( &lo2, -0.5, -0.5, val[i][8] );
    zVec3DCreate( &hi2, 1.5, 1.5, val[i][8] + val[i][1] );
    create_box_ph( &ph1, &lo, &hi, &r, val[i][0], 1 );
    create_box_ph( &ph2, &lo2, &hi2, &r2, val[i][0], 1 );
    if( !zIntersectPH3D( &ph1, &ph2, &ph ) ||
        fabs( volume_ph( &ph ) - 2.25*val[i][1] ) > 1.0e-5 * 2.25*val[i][1] ) fail++;
    zPH3DDestroy( &ph );
    zPH3DDestroy( &ph1 );
    zPH3DDestroy( &ph2 );
  }
  if( fail > 0 ) eprintf( "%d failures\n", fail );
  zAssert( zIntersectPH3D (thin box slightly tilted relative to a box), fail == 0 );
}

void assert_intersect_ph_random(void)
{
  zPH3D ph1, ph2, ph, ph_brep;
  zVec3D v[100];
  zVec3DData data;
  double offset;
  int i, k;
  bool result = true;

  for( k=0; k<N/10; k++ ){
    for( i=0; i<100; i++ )
      zVec3DCreatePolar( &v[i], zRandF(0.5,1), zRandF(0,zPI), zRandF(-zPI,zPI) );
    zVec3DDataAssignArrayDirect( &data, v, 100 );
    zVec3DDataConvexHull( &data, &ph1 );
    zVec3DDataDestroy( &data );
    offset = zRandF(0,0.3); /* so that the polyhedra intersect */
    for( i=0; i<100; i++ ){
      zVec3DCreatePolar( &v[i], zRandF(0.5,1), zRandF(0,zPI), zRandF(-zPI,zPI) );
      v[i].c.x += offset; v[i].c.y += offset; v[i].c.z += offset;
    }
    zVec3DDataAssignArrayDirect( &data, v, 100 );
    zVec3DDataConvexHull( &data, &ph2 );
    zVec3DDataDestroy( &data );
    if( !zIntersectPH3D( &ph1, &ph2, &ph ) || !zIntersectPH3DBREP( &ph1, &ph2, &ph_brep ) ){
      result = false;
    } else{
      if( !zIsTol( volume_ph( &ph ) - volume_ph( &ph_brep ), 1.0e-6 ) ) result = false;
      zPH3DDestroy( &ph );
      zPH3DDestroy( &ph_brep );
    }
    zPH3DDestroy( &ph1 );
    zPH3DDestroy( &ph2 );
  }
  zAssert( zIntersectPH3D (random polyhedra), result );
}

/* a random margin and a gap that is apart from the margin, where the shapes are in collision with
 * each other if the gap is less than the margin. A negative gap means that the shapes intersect. */
bool gap_rand(double *margin, double *gap)
{
  double d;

  *margin = zRandI(0,2) == 0 ? 0 : zRandF(-0.5,0.5);
  d = zRandF(0.01,1);
  if( zRandI(0,1) == 0 ) d = -d;
  *gap = *margin + d;
  return d < 0;
}

/* a random orthonormal basis, where n is the normal vector of the plane spanned by u and w. */
void basis_rand(zVec3D *u, zVec3D *w, zVec3D *n)
{
  zVec3DCreate( n, zRandF(-1,1), zRandF(-1,1), zRandF(-1,1) );
  zVec3DNormalizeDRC( n, 0 );
  zVec3DOrthonormal( n, u );
  zVec3DOuterProd( n, u, w );
}

/* a point p + a*u + b*w + h*n. */
zVec3D *point_on_basis(const zVec3D *p, const zVec3D *u, double a, const zVec3D *w, double b, const zVec3D *n, double h, zVec3D *v)
{
  zVec3DCopy( p, v );
  zVec3DCatDRC( v, a, u );
  zVec3DCatDRC( v, b, w );
  return zVec3DCatDRC( v, h, n );
}

/* an edge and a triangle above a plane, the lowest points of which are at the height of the gap. The
 * highest points are high enough so that the signed distance is the gap. */
void assert_colchk_plane(void)
{
  zPlane3D plane;
  zEdge3D edge;
  zTri3D tri;
  zVec3D p, u, w, n, v[3];
  double margin, gap;
  int i, j;
  bool expected, result_edge = true, result_tri = true, result_touch = true;

  for( i=0; i<N; i++ ){
    basis_rand( &u, &w, &n );
    zVec3DCreate( &p, zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
    zPlane3DCreate( &plane, &p, &n );
    if( zRandI(0,1) == 0 ) zVec3DRevDRC( &n ); /* below the plane */
    expected = gap_rand( &margin, &gap );
    point_on_basis( &p, &u, zRandF(-5,5), &w, zRandF(-5,5), &n, gap, &v[0] );
    for( j=1; j<3; j++ )
      point_on_basis( &v[0], &u, zRandF(-5,5), &w, zRandF(-5,5), &n, zRandF(3.5,5), &v[j] );
    zEdge3DCreate( &edge, &v[0], &v[1] );
    if( zColChkEdgePlane3D( &edge, &plane, margin ) != expected ) result_edge = false;
    zEdge3DCreate( &edge, &v[1], &v[0] );
    if( zColChkEdgePlane3D( &edge, &plane, margin ) != expected ) result_edge = false;
    zTri3DCreate( &tri, &v[i%3], &v[(i+1)%3], &v[(i+2)%3] );
    if( zColChkTriPlane3D( &tri, &plane, margin ) != expected ) result_tri = false;
    /* touching within the rounding error */
    point_on_basis( &p, &u, zRandF(-5,5), &w, zRandF(-5,5), &n, 0, &v[0] );
    zEdge3DCreate( &edge, &v[0], &v[1] );
    zTri3DCreate( &tri, &v[0], &v[1], &v[2] );
    if( zColChkEdgePlane3D( &edge, &plane, -zTOL ) || !zColChkEdgePlane3D( &edge, &plane, zTOL ) ||
        zColChkTriPlane3D( &tri, &plane, -zTOL ) || !zColChkTriPlane3D( &tri, &plane, zTOL ) ) result_touch = false;
  }
  zAssert( zColChkEdgePlane3D, result_edge );
  zAssert( zColChkTriPlane3D, result_tri );
  zAssert( zColChkEdgePlane3D + zColChkTriPlane3D (touching case), result_touch );
}

/* an edge and a triangle above a triangle, the lowest vertices of which are above an inner point of
 * the latter at the height of the gap. The highest vertices are high enough and the inner point is
 * far enough from the edges of the latter so that the signed distance is the gap. */
void assert_colchk_tri(void)
{
  zEdge3D edge;
  zTri3D tri1, tri2;
  zVec3D p, u, w, n, v1[3], v2[3];
  double margin, gap;
  int i, j;
  bool expected, result_edge = true, result_tri = true, result_touch = true;

  for( i=0; i<N; i++ ){
    basis_rand( &u, &w, &n );
    zVec3DCreate( &p, zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
    for( j=0; j<3; j++ ) /* a triangle that includes the circle of radius 5 around p */
      point_on_basis( &p, &u, 10*cos(zPIx2*j/3), &w, 10*sin(zPIx2*j/3), &n, 0, &v1[j] );
    zTri3DCreate( &tri1, &v1[0], &v1[1], &v1[2] );
    expected = gap_rand( &margin, &gap );
    point_on_basis( &p, &u, zRandF(-1.5,1.5), &w, zRandF(-1.5,1.5), &n, gap, &v2[0] );
    point_on_basis( &v2[0], &u, 0, &w, 0, &n, zRandF(3.5,5), &v2[1] );
    zEdge3DCreate( &edge, &v2[0], &v2[1] );
    if( zColChkEdgeTri3D( &edge, &tri1, margin ) != expected ) result_edge = false;
    for( j=1; j<3; j++ )
      point_on_basis( &v2[0], &u, zRandF(-0.5,0.5), &w, zRandF(-0.5,0.5), &n, zRandF(3.5,5), &v2[j] );
    zTri3DCreate( &tri2, &v2[i%3], &v2[(i+1)%3], &v2[(i+2)%3] );
    if( zColChkTri3D( &tri1, &tri2, margin ) != expected ||
        zColChkTri3D( &tri2, &tri1, margin ) != expected ) result_tri = false;
    /* a coplanar triangle sharing an area, which has no volume, and an edge on the plane */
    for( j=0; j<3; j++ )
      point_on_basis( &p, &u, zRandF(-3,3), &w, zRandF(-3,3), &n, 0, &v2[j] );
    zTri3DCreate( &tri2, &v2[0], &v2[1], &v2[2] );
    zEdge3DCreate( &edge, &v2[0], &v2[1] );
    if( zColChkTri3D( &tri1, &tri2, -zTOL ) || !zColChkTri3D( &tri1, &tri2, zTOL ) ||
        zColChkEdgeTri3D( &edge, &tri1, -zTOL ) || !zColChkEdgeTri3D( &edge, &tri1, zTOL ) ) result_touch = false;
  }
  zAssert( zColChkEdgeTri3D, result_edge );
  zAssert( zColChkTri3D, result_tri );
  zAssert( zColChkEdgeTri3D + zColChkTri3D (coplanar case), result_touch );
}

/* an edge and a triangle on, touching, crossing and apart from a plane of various sizes and positions. */
void assert_intersect_edge_plane(void)
{
  zVec3D p, q, u, w, n, v[3], x, ip[3];
  zPlane3D plane;
  zEdge3D edge;
  zTri3D tri;
  double scale, offset, tol, h0, h1;
  int i, j, num, num_expected;
  bool result_edge = true, result_tri = true;

  for( i=0; i<N*10; i++ ){
    scale = pow( 10, zRandF(-6,6) );
    offset = i % 2 ? 100 : 1;
    basis_rand( &u, &w, &n );
    zVec3DCreate( &p, zRandF(-offset,offset), zRandF(-offset,offset), zRandF(-offset,offset) );
    h0 = zRandF(0.1,1) * ( zRandI(0,1) ? 1 : -1 );
    h1 = zRandF(0.1,1) * ( zRandI(0,1) ? 1 : -1 );
    switch( i % 5 ){
    case 0: h0 = h1 = 0; num_expected = 2; break; /* on the plane */
    case 1: h0 = 0;      num_expected = 1; break; /* touching the plane at an endpoint */
    case 2: h1 = 0;      num_expected = 1; break;
    case 3: h1 = h1 * h0 < 0 ? h1 : -h1; num_expected = 1; break; /* crossing the plane */
    default: h1 = h1 * h0 > 0 ? h1 : -h1; num_expected = 0; /* apart from the plane */
    }
    point_on_basis( &p, &u, zRandF(-1,1), &w, zRandF(-1,1), &n, 0, &q );
    point_on_basis( &p, &u, zRandF(-1,1), &w, zRandF(-1,1), &n, h0, &v[0] );
    point_on_basis( &p, &u, zRandF(-1,1), &w, zRandF(-1,1), &n, h1, &v[1] );
    point_on_basis( &p, &u, zRandF(-1,1), &w, zRandF(-1,1), &n, h0, &v[2] );
    zVec3DMulDRC( &q, scale );
    for( j=0; j<3; j++ ) zVec3DMulDRC( &v[j], scale );
    zPlane3DCreate( &plane, &q, &n );
    tol = 1.0e-13 * ( offset + 1 ) * scale;
    zEdge3DCreate( &edge, &v[0], &v[1] );
    if( ( num = zIntersectEdgePlane3D( &edge, &plane, ip ) ) != num_expected ) result_edge = false;
    if( num == 2 && ( !zVec3DMatch( &ip[0], &v[0] ) || !zVec3DMatch( &ip[1], &v[1] ) ) ) result_edge = false;
    if( num == 1 ){
      zVec3DInterDiv( &v[0], &v[1], h0/(h0-h1), &x );
      if( zVec3DDist( &ip[0], &x ) > tol ) result_edge = false;
    }
    /* the first and the last vertices are at the same height */
    num_expected = i % 5 == 0 ? 3 : ( i % 5 == 1 || i % 5 == 3 ? 2 : num_expected );
    zTri3DCreate( &tri, &v[0], &v[1], &v[2] );
    if( ( num = zIntersectTriPlane3D( &tri, &plane, ip ) ) != num_expected ) result_tri = false;
    for( j=0; j<num; j++ )
      if( fabs( zPlane3DDistFromPoint( &plane, &ip[j] ) ) > tol ) result_tri = false;
  }
  zAssert( zIntersectEdgePlane3D, result_edge );
  zAssert( zIntersectTriPlane3D, result_tri );
}

/* distance from a point to the boundary of a triangle. */
double tri_boundary_dist(const zTri3D *tri, const zVec3D *p)
{
  zEdge3D edge;
  double d, dmin = HUGE_VAL;
  int i;

  for( i=0; i<3; i++ ){
    zEdge3DCreate( &edge, zTri3DVert(tri,i), zTri3DVertNext(tri,i) );
    if( ( d = zEdge3DDistFromPoint( &edge, p ) ) < dmin ) dmin = d;
  }
  return dmin;
}

/* area of a convex polygon. */
double polygon_area(const zVec3D v[], int n)
{
  zVec3D e1, e2, s;
  int i;

  zVec3DZero( &s );
  for( i=1; i<n-1; i++ ){
    zVec3DSub( &v[i], &v[0], &e1 );
    zVec3DSub( &v[i+1], &v[0], &e2 );
    zVec3DOuterProd( &e1, &e2, &e1 );
    zVec3DAddDRC( &s, &e1 );
  }
  return 0.5 * zVec3DNorm( &s );
}

/* area of the intersection of two 2D triangles. */
double tri2D_intersection_area(const zVec2D v1[], const zVec2D v2[])
{
  zPG2D pg1, pg2, pgcol;
  double area = 0;
  int i;

  zPG2DAlloc( &pg1, 3, 0 );
  zPG2DAlloc( &pg2, 3, 0 );
  zPG2DInit( &pgcol );
  for( i=0; i<3; i++ ){
    zVec2DCopy( &v1[i], zPG2DVert(&pg1,i) );
    zVec2DCopy( &v2[i], zPG2DVert(&pg2,i) );
  }
  if( zIntersectPG2DStatus( &pg1, &pg2, &pgcol ) == ZEO_INTERSECT_SOLID ) area = fabs( zPG2DArea( &pgcol ) );
  zPG2DDestroy( &pg1 );
  zPG2DDestroy( &pg2 );
  zPG2DDestroy( &pgcol );
  return area;
}

/* a triangle on a grid or at random, which is not thin. */
void tri2D_rand(zVec2D v[], bool on_grid)
{
  zVec2D e1, e2;
  int i;

  do{
    for( i=0; i<3; i++ )
      if( on_grid )
        zVec2DCreate( &v[i], zRandI(-2,2), zRandI(-2,2) );
      else
        zVec2DCreate( &v[i], zRandF(-2,2), zRandF(-2,2) );
    zVec2DSub( &v[1], &v[0], &e1 );
    zVec2DSub( &v[2], &v[0], &e2 );
  } while( fabs( zVec2DOuterProd( &e1, &e2 ) ) < 0.5 );
}

/* intersection of an edge / a triangle and a triangle on the same plane or not. All the points have to be on
 * both, and to be endpoints of the edge or on the boundary of either triangle. On the same plane, the area of
 * the intersection has to coincide with that in 2D. */
void assert_intersect_tri(void)
{
  zVec2D q1[3], q2[3];
  zVec3D p, u, w, n, v1[3], v2[3], ip[6];
  zTri3D tri1, tri2;
  zEdge3D edge;
  double scale, offset, tol, d;
  int i, j, num;
  bool on_plane, on_grid;
  bool result_edge = true, result_tri = true, result_area = true, result_through = true;

  for( i=0; i<N*10; i++ ){
    on_plane = i % 2 == 0;
    on_grid = i / 2 % 2 == 0;
    offset = i / 4 % 2 == 0 ? 0 : 10;
    scale = pow( 10, zRandF(-4,4) );
    tol = 1.0e-13 * ( offset + 1 ) * scale;
    basis_rand( &u, &w, &n );
    zVec3DCreate( &p, zRandF(-offset,offset), zRandF(-offset,offset), zRandF(-offset,offset) );
    tri2D_rand( q1, on_grid );
    tri2D_rand( q2, on_grid );
    for( j=0; j<3; j++ ){
      d = on_plane ? 0 : ( on_grid ? zRandI(-1,1) : zRandF(-2,2) );
      point_on_basis( &p, &u, q1[j].c.x, &w, q1[j].c.y, &n, 0, &v1[j] );
      point_on_basis( &p, &u, q2[j].c.x, &w, q2[j].c.y, &n, d, &v2[j] );
      zVec3DMulDRC( &v1[j], scale );
      zVec3DMulDRC( &v2[j], scale );
    }
    zTri3DCreate( &tri1, &v1[0], &v1[1], &v1[2] );
    zTri3DCreate( &tri2, &v2[0], &v2[1], &v2[2] );
    zEdge3DCreate( &edge, &v2[0], &v2[1] );
    /* edge and triangle */
    num = zIntersectEdgeTri3D( &edge, &tri1, ip );
    if( num < 0 || num > 2 || ( num == 0 ? zColChkEdgeTri3D( &edge, &tri1, -tol ) : !zColChkEdgeTri3D( &edge, &tri1, tol ) ) )
      result_edge = false;
    for( j=0; j<num; j++ ){
      if( zTri3DDistFromPoint( &tri1, &ip[j] ) > tol || zEdge3DDistFromPoint( &edge, &ip[j] ) > tol ) result_edge = false;
      if( num == 2 && zVec3DDist( &ip[j], &v2[0] ) > tol && zVec3DDist( &ip[j], &v2[1] ) > tol &&
          tri_boundary_dist( &tri1, &ip[j] ) > tol ) result_edge = false;
    }
    /* two triangles */
    num = zIntersectTri3D( &tri1, &tri2, ip );
    if( num < 0 || num > 6 || ( num == 0 ? zColChkTri3D( &tri1, &tri2, -tol ) : !zColChkTri3D( &tri1, &tri2, tol ) ) )
      result_tri = false;
    for( j=0; j<num; j++ )
      if( zTri3DDistFromPoint( &tri1, &ip[j] ) > tol || zTri3DDistFromPoint( &tri2, &ip[j] ) > tol ||
          ( tri_boundary_dist( &tri1, &ip[j] ) > tol && tri_boundary_dist( &tri2, &ip[j] ) > tol ) ) result_tri = false;
    if( on_plane &&
        fabs( polygon_area( ip, num ) - tri2D_intersection_area( q1, q2 ) * scale * scale ) > 100 * tol * scale )
      result_area = false;
    /* an edge on the plane which passes through the triangle from an outside point to another via the barycenter */
    zTri3DBarycenter( &tri1, &p );
    d = zRandF(-zPI,zPI);
    point_on_basis( &p, &u, 10*scale*cos(d), &w, 10*scale*sin(d), &n, 0, &v2[0] );
    point_on_basis( &p, &u,-10*scale*cos(d), &w,-10*scale*sin(d), &n, 0, &v2[1] );
    zEdge3DCreate( &edge, &v2[0], &v2[1] );
    tol *= 10;
    if( zIntersectEdgeTri3D( &edge, &tri1, ip ) != 2 ||
        tri_boundary_dist( &tri1, &ip[0] ) > tol || tri_boundary_dist( &tri1, &ip[1] ) > tol ||
        zEdge3DDistFromPoint( &edge, &ip[0] ) > tol || zEdge3DDistFromPoint( &edge, &ip[1] ) > tol ||
        zVec3DDist( &ip[0], &ip[1] ) < 0.01 * scale ) result_through = false;
  }
  zAssert( zIntersectEdgeTri3D, result_edge );
  zAssert( zIntersectEdgeTri3D (passing through on the same plane), result_through );
  zAssert( zIntersectTri3D, result_tri );
  zAssert( zIntersectTri3D (area on the same plane), result_area );
}

/* thin or degenerate triangles of various sizes against the GJK algorithm. */
void assert_colchk_tri_scale(void)
{
  zVec3D v1[3], v2[3], u, w, c1, c2;
  zVec3DData data1, data2, data3;
  zEdge3D edge;
  zTri3D tri1, tri2;
  double height[] = { 1, 1.0e-6, 1.0e-10, 1.0e-13, 1.0e-14, 1.0e-15, 0 };
  double scale, margin, d_tri, d_edge;
  int i, j;
  bool result_edge = true, result_tri = true, result_segment = true;

  for( i=0; i<N*10; i++ ){
    scale = pow( 10, zRandF(-6,6) );
    margin = scale * ( i % 2 ? 0 : zRandF(-0.05,0.05) );
    zVec3DCreate( &v1[0], zRandF(-1,1), zRandF(-1,1), zRandF(-1,1) );
    zVec3DCreate( &u, zRandF(-1,1), zRandF(-1,1), zRandF(-1,1) );
    zVec3DCreate( &w, zRandF(-1,1), zRandF(-1,1), zRandF(-1,1) );
    zVec3DAdd( &v1[0], &u, &v1[1] );
    zVec3DCat( &v1[0], zRandF(0,1), &u, &v1[2] );
    zVec3DCatDRC( &v1[2], height[i%7], &w );
    for( j=0; j<3; j++ ){
      zVec3DMulDRC( &v1[j], scale );
      zVec3DCreate( &v2[j], scale*zRandF(-1,1), scale*zRandF(-1,1), scale*zRandF(-1,1) );
    }
    zTri3DCreate( &tri1, &v1[0], &v1[1], &v1[2] );
    zTri3DCreate( &tri2, &v2[0], &v2[1], &v2[2] );
    zEdge3DCreate( &edge, &v2[0], &v2[1] );
    zVec3DDataAssignArrayDirect( &data1, v1, 3 );
    zVec3DDataAssignArrayDirect( &data2, v2, 3 );
    zVec3DDataAssignArrayDirect( &data3, v2, 2 );
    d_tri = -zGJKDepth( &data1, &data2, &c1, &c2 );
    d_edge = -zGJKDepth( &data1, &data3, &c1, &c2 );
    zVec3DDataDestroy( &data1 );
    zVec3DDataDestroy( &data2 );
    zVec3DDataDestroy( &data3 );
    if( fabs( d_tri - margin ) > 1.0e-12 * scale &&
        ( zColChkTri3D( &tri1, &tri2, margin ) != ( d_tri < margin ) ||
          zColChkTri3D( &tri2, &tri1, margin ) != ( d_tri < margin ) ) ) result_tri = false;
    if( fabs( d_edge - margin ) > 1.0e-12 * scale &&
        zColChkEdgeTri3D( &edge, &tri1, margin ) != ( d_edge < margin ) ) result_edge = false;
    /* two segments crossing each other, the signed distance between which is zero */
    zVec3DMid( &v1[0], &v1[1], &c1 );
    zVec3DSub( &c1, &v2[0], &c2 );
    zVec3DAdd( &c1, &c2, &v2[1] );
    zEdge3DCreate( &edge, &v2[0], &v2[1] );
    zTri3DCreate( &tri1, &v1[0], &v1[1], &v1[1] );
    if( zColChkEdgeTri3D( &edge, &tri1, -1.0e-12*scale ) ||
        !zColChkEdgeTri3D( &edge, &tri1, 1.0e-12*scale ) ) result_segment = false;
  }
  zAssert( zColChkEdgeTri3D (triangles of various sizes), result_edge );
  zAssert( zColChkTri3D (triangles of various sizes), result_tri );
  zAssert( zColChkEdgeTri3D (crossing segments), result_segment );
}

/* boxes apart from each other along an axis or from a corner. */
void assert_colchk_ph(void)
{
  zPH3D ph1, ph2;
  zVec3D lo, hi, lo2, hi2, p1, p2;
  zMat3D r;
  double margin, gap, d;
  int i, k;
  bool expected, result = true, result_diagonal = true, result_negative = true;

  for( i=0; i<N/10; i++ ){
    zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI_2,zPI_2), zRandF(-zPI,zPI) );
    zVec3DCreate( &lo, zRandF(-5,-2), zRandF(-5,-2), zRandF(-5,-2) );
    zVec3DCreate( &hi, zRandF(2,5), zRandF(2,5), zRandF(2,5) );
    create_box_ph( &ph1, &lo, &hi, &r, 0, 1 );
    /* along an axis */
    expected = gap_rand( &margin, &gap );
    k = zRandI(0,2);
    zVec3DCopy( &lo, &lo2 );
    zVec3DCopy( &hi, &hi2 );
    lo2.e[k] = hi.e[k] + gap;
    hi2.e[k] = lo2.e[k] + zRandF(2,5);
    create_box_ph( &ph2, &lo2, &hi2, &r, 0, 1 );
    if( zColChkPH3D( &ph1, &ph2, margin, NULL, NULL ) != expected ) result = false;
    zPH3DDestroy( &ph2 );
    /* identical boxes, the penetration depth of which is the minimum size */
    d = zMin3( hi.c.x - lo.c.x, hi.c.y - lo.c.y, hi.c.z - lo.c.z );
    if( !zColChkPH3D( &ph1, &ph1, -0.99*d, NULL, NULL ) || zColChkPH3D( &ph1, &ph1, -1.01*d, NULL, NULL ) ) result_negative = false;
    /* from a corner */
    gap = zRandF(0.1,1);
    for( k=0; k<3; k++ ){
      lo2.e[k] = hi.e[k] + gap;
      hi2.e[k] = lo2.e[k] + zRandF(1,5);
    }
    create_box_ph( &ph2, &lo2, &hi2, &r, 0, 1 );
    d = sqrt(3) * gap;
    if( zColChkPH3D( &ph1, &ph2, 0.99*d, &p1, &p2 ) || !zColChkPH3D( &ph1, &ph2, 1.01*d, NULL, NULL ) ||
        !zEqual( zVec3DDist( &p1, &p2 ), d, zTOL*10 ) ) result_diagonal = false;
    zPH3DDestroy( &ph1 );
    zPH3DDestroy( &ph2 );
  }
  zAssert( zColChkPH3D, result );
  zAssert( zColChkPH3D (diagonal case), result_diagonal );
  zAssert( zColChkPH3D (negative margin), result_negative );
}

/* a box and the corresponding polyhedron. */
void create_box_and_ph(zBox3D *box, zPH3D *ph, const zVec3D *c, const zVec3D *u, const zVec3D *w, const zVec3D *n, double du, double dw, double dn)
{
  zBox3DCreate( box, c, u, w, n, du, dw, dn );
  zBox3DToPH( box, ph );
}

/* boxes face to face with each other, the difference between the gap and the margin of which is tiny,
 * and boxes almost coinciding with each other. A pair of boxes in collision as polyhedra also has to be
 * in collision as boxes. */
void assert_colchk_ph_tiny(void)
{
  zPH3D ph1, ph2;
  zBox3D box1, box2;
  zVec3D c1, c2, u, w, n;
  double offset[] = { 0, 10, 1000 }, e, margin, gap, s1, s2, sn1, sn2;
  int i, j, k;
  bool ret, result = true, result_touch = true, result_box = true, result_coincide = true;

  for( i=0; i<N; i++ ){
    j = i % 3;
    e = 1.0e-14 * ( offset[j] + 10 );
    zVec3DCreate( &c1, zRandF(-1,1)*offset[j], zRandF(-1,1)*offset[j], zRandF(-1,1)*offset[j] );
    basis_rand( &u, &w, &n );
    s1 = zRandF(0.5,2);
    s2 = zRandF(0.5,2);
    sn1 = zRandF(0.1,2);
    sn2 = zRandF(0.1,2);
    create_box_and_ph( &box1, &ph1, &c1, &u, &w, &n, s1, s1, sn1 );
    for( k=-1; k<=1; k++ ){
      margin = 100 * e * k;
      gap = margin + ( zRandI(0,1) ? 1 : -1 ) * zRandF(5,50) * e;
      point_on_basis( &c1, &u, zRandF(-0.4,0.4), &w, zRandF(-0.4,0.4), &n, 0.5*(sn1+sn2)+gap, &c2 );
      create_box_and_ph( &box2, &ph2, &c2, &u, &w, &n, s2, s2, sn2 );
      if( ( ret = zColChkPH3D( &ph1, &ph2, margin, NULL, NULL ) ) != ( gap < margin ) ) result = false;
      if( ret && !zColChkBox3D( &box1, &box2, margin ) ) result_box = false;
      zPH3DDestroy( &ph2 );
    }
    /* touching boxes */
    point_on_basis( &c1, &u, zRandF(-0.4,0.4), &w, zRandF(-0.4,0.4), &n, 0.5*(sn1+sn2), &c2 );
    create_box_and_ph( &box2, &ph2, &c2, &u, &w, &n, s2, s2, sn2 );
    if( zColChkPH3D( &ph1, &ph2, 0, NULL, NULL ) || !zColChkPH3D( &ph1, &ph2, 10*e, NULL, NULL ) ) result_touch = false;
    zPH3DDestroy( &ph2 );
    /* boxes almost coinciding with each other */
    point_on_basis( &c1, &u, zRandF(-1,1)*1.0e-12, &w, zRandF(-1,1)*1.0e-12, &n, zRandF(-0.9,0.9)*sn1, &c2 );
    create_box_and_ph( &box2, &ph2, &c2, &u, &w, &n, s1, s1, sn1 );
    if( !zColChkPH3D( &ph1, &ph2, zTOL, NULL, NULL ) || !zColChkPH3D( &ph1, &ph2, 0, NULL, NULL ) ) result_coincide = false;
    zPH3DDestroy( &ph2 );
    zPH3DDestroy( &ph1 );
  }
  zAssert( zColChkPH3D (tiny gap), result );
  zAssert( zColChkPH3D + zColChkBox3D (consistency for tiny gap), result_box );
  zAssert( zColChkPH3D (touching boxes), result_touch );
  zAssert( zColChkPH3D (almost coinciding boxes), result_coincide );
}

/* sets of points given as an array and a list, the convex hulls of which are apart from each other,
 * touching each other or overlapping. */
void assert_colchk_vec3D_data(void)
{
  zVec3D v1[8], v2[8], c1, c2, u, w, n, p1, p2, q1, q2;
  zVec3DData data1, data2;
  double margin, gap;
  int i, j;
  bool expected, result_data = true, result_array = true, result_pair = true;

  for( i=0; i<N; i++ ){
    expected = gap_rand( &margin, &gap );
    zVec3DCreate( &c1, zRandF(-5,5), zRandF(-5,5), zRandF(-5,5) );
    basis_rand( &u, &w, &n );
    zVec3DCat( &c1, 2+gap, &n, &c2 );
    for( j=0; j<8; j++ ){
      point_on_basis( &c1, &u, j & 1 ? 2 : -2, &w, j & 2 ? 2 : -2, &n, j & 4 ? 1 : -1, &v1[j] );
      point_on_basis( &c2, &u, j & 1 ? 2 : -2, &w, j & 2 ? 2 : -2, &n, j & 4 ? 1 : -1, &v2[j] );
    }
    zVec3DDataAssignArrayDirect( &data1, v1, 8 );
    zVec3DDataInitList( &data2 );
    for( j=0; j<8; j++ ) zVec3DDataAdd( &data2, &v2[j] );
    if( zColChkVec3DData( &data1, &data2, margin, &p1, &p2 ) != expected ||
        zColChkVec3DData( &data1, &data2, margin, NULL, NULL ) != expected ) result_data = false;
    if( zColChkVec3DArray( v1, 8, v2, 8, margin, &q1, &q2 ) != expected ) result_array = false;
    if( !zVec3DEqual( &p1, &q1 ) || !zVec3DEqual( &p2, &q2 ) ) result_pair = false;
    if( ( margin <= 0 || gap > 0 ) && !zIsTol( zVec3DDist( &p1, &p2 ) - fabs( gap ), zTOL*10 ) ) result_pair = false;
    zVec3DDataDestroy( &data1 );
    zVec3DDataDestroy( &data2 );
  }
  zAssert( zColChkVec3DData, result_data );
  zAssert( zColChkVec3DArray, result_array );
  zAssert( zColChkVec3DData + zColChkVec3DArray (pair of points), result_pair );
}

/* convex polytopes for the reference of the signed distance */
typedef struct{
  int nv, ne, nn;
  zVec3D v[8];
  int e[12][2];
  zVec3D n[3]; /* normal vectors of faces */
} polytope_t;

static void polytope_edge(polytope_t *pt, const zVec3D *v0, const zVec3D *v1)
{
  pt->nv = 2; pt->ne = 1; pt->nn = 0;
  zVec3DCopy( v0, &pt->v[0] );
  zVec3DCopy( v1, &pt->v[1] );
  pt->e[0][0] = 0; pt->e[0][1] = 1;
}

static void polytope_tri(polytope_t *pt, const zVec3D *v0, const zVec3D *v1, const zVec3D *v2)
{
  zVec3D e1, e2;
  int i;

  pt->nv = 3; pt->ne = 3; pt->nn = 1;
  zVec3DCopy( v0, &pt->v[0] );
  zVec3DCopy( v1, &pt->v[1] );
  zVec3DCopy( v2, &pt->v[2] );
  for( i=0; i<3; i++ ){
    pt->e[i][0] = i; pt->e[i][1] = (i+1)%3;
  }
  zVec3DSub( v1, v0, &e1 );
  zVec3DSub( v2, v0, &e2 );
  zVec3DOuterProd( &e1, &e2, &pt->n[0] );
}

/* a box with the center c, the axes a[] and the half sizes h[]. */
static void polytope_box(polytope_t *pt, const zVec3D *c, const zVec3D a[], const double h[])
{
  int i, k, n = 0;

  pt->nv = 8; pt->ne = 12; pt->nn = 3;
  for( i=0; i<8; i++ ){
    zVec3DCopy( c, &pt->v[i] );
    for( k=0; k<3; k++ )
      zVec3DCatDRC( &pt->v[i], ( i>>k & 1 ) ? h[k] : -h[k], &a[k] );
  }
  for( k=0; k<3; k++ ){
    zVec3DCopy( &a[k], &pt->n[k] );
    for( i=0; i<8; i++ )
      if( !( i>>k & 1 ) ){
        pt->e[n][0] = i; pt->e[n][1] = i | 1<<k; n++;
      }
  }
}

/* separation of two polytopes along an axis, which is negative if their projections overlap. */
static double polytope_sep(const polytope_t *pt1, const polytope_t *pt2, const zVec3D *a)
{
  zVec3D u;
  double p, min1 = HUGE_VAL, max1 = -HUGE_VAL, min2 = HUGE_VAL, max2 = -HUGE_VAL;
  int i;

  if( zVec3DNorm( a ) < 1.0e-10 ) return -HUGE_VAL;
  zVec3DNormalize( a, 0, &u );
  for( i=0; i<pt1->nv; i++ ){
    p = zVec3DInnerProd( &u, &pt1->v[i] );
    if( p < min1 ) min1 = p;
    if( p > max1 ) max1 = p;
  }
  for( i=0; i<pt2->nv; i++ ){
    p = zVec3DInnerProd( &u, &pt2->v[i] );
    if( p < min2 ) min2 = p;
    if( p > max2 ) max2 = p;
  }
  return zMax( min2 - max1, min1 - max2 );
}

/* the maximum separation along the directions between all pairs of features of two polytopes,
 * which include the direction of the shortest translation to separate or to contact them. */
static double polytope_sep_feature(const polytope_t *pt1, const polytope_t *pt2)
{
  zVec3D a, d, w;
  double s, smax = -HUGE_VAL;
  int i, j;

  for( i=0; i<pt1->nv; i++ ) /* vertex-vertex */
    for( j=0; j<pt2->nv; j++ ){
      zVec3DSub( &pt2->v[j], &pt1->v[i], &a );
      if( ( s = polytope_sep( pt1, pt2, &a ) ) > smax ) smax = s;
    }
  for( i=0; i<pt1->ne; i++ ){ /* edge-vertex */
    zVec3DSub( &pt1->v[pt1->e[i][1]], &pt1->v[pt1->e[i][0]], &d );
    for( j=0; j<pt2->nv; j++ ){
      zVec3DSub( &pt2->v[j], &pt1->v[pt1->e[i][0]], &w );
      zVec3DOuterProd( &d, &w, &a );
      zVec3DOuterProd( &a, &d, &a );
      if( ( s = polytope_sep( pt1, pt2, &a ) ) > smax ) smax = s;
    }
    for( j=0; j<pt2->ne; j++ ){ /* edge-edge */
      zVec3DSub( &pt2->v[pt2->e[j][1]], &pt2->v[pt2->e[j][0]], &w );
      zVec3DOuterProd( &d, &w, &a );
      if( ( s = polytope_sep( pt1, pt2, &a ) ) > smax ) smax = s;
    }
    for( j=0; j<pt1->nn; j++ ){ /* in-plane normals of flat polytopes */
      zVec3DOuterProd( &pt1->n[j], &d, &a );
      if( ( s = polytope_sep( pt1, pt2, &a ) ) > smax ) smax = s;
    }
    for( j=0; j<pt2->nn; j++ ){
      zVec3DOuterProd( &pt2->n[j], &d, &a );
      if( ( s = polytope_sep( pt1, pt2, &a ) ) > smax ) smax = s;
    }
  }
  for( i=0; i<pt1->nn; i++ ) /* face normal */
    if( ( s = polytope_sep( pt1, pt2, &pt1->n[i] ) ) > smax ) smax = s;
  return smax;
}

/* the signed distance between two convex polytopes. */
static double polytope_signed_dist(const polytope_t *pt1, const polytope_t *pt2)
{
  return zMax( polytope_sep_feature( pt1, pt2 ), polytope_sep_feature( pt2, pt1 ) );
}

static void vec3D_rand(zVec3D *v, double r)
{
  zVec3DCreate( v, zRandF(-r,r), zRandF(-r,r), zRandF(-r,r) );
}

static void attitude_rand(zVec3D a[])
{
  zMat3D m;

  zMat3DFromZYX( &m, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
  zVec3DCopy( &m.v[0], &a[0] );
  zVec3DCopy( &m.v[1], &a[1] );
  zVec3DCopy( &m.v[2], &a[2] );
}

#define SD_TOL 1.0e-6
#define CHECK_COLCHK(func,s1,s2,d) ( func( s1, s2, (d) + SD_TOL ) && !func( s1, s2, (d) - SD_TOL ) )

/* random pairs of shapes are checked with margins slightly larger and smaller than the signed
 * distance between them computed from all pairs of features. */
void assert_colchk_signed_dist(void)
{
  polytope_t pt1, pt2;
  zEdge3D edge;
  zTri3D tri1, tri2;
  zAABox3D ab1, ab2;
  zBox3D b1, b2;
  zPH3D ph1, ph2;
  zVec3DData data;
  zVec3D v[6], c1, c2, a1[3], a2[3], xyz[3];
  double h1[3], h2[3], d;
  int i, k;
  bool result_edgetri = true, result_tri = true, result_triaabox = true, result_aabox = true, result_box = true, result_ph = true;

  zVec3DCopy( ZVEC3DX, &xyz[0] );
  zVec3DCopy( ZVEC3DY, &xyz[1] );
  zVec3DCopy( ZVEC3DZ, &xyz[2] );
  for( i=0; i<N; i++ ){
    for( k=0; k<6; k++ ) vec3D_rand( &v[k], 2 );
    zVec3DCatDRC( &v[3], 1, ZVEC3DX ); /* shifted so that they are apart in some cases */
    zVec3DCatDRC( &v[4], 1, ZVEC3DX );
    zVec3DCatDRC( &v[5], 1, ZVEC3DX );
    /* edge vs triangle */
    zEdge3DCreate( &edge, &v[3], &v[4] );
    zTri3DCreate( &tri1, &v[0], &v[1], &v[2] );
    polytope_edge( &pt1, &v[3], &v[4] );
    polytope_tri( &pt2, &v[0], &v[1], &v[2] );
    d = polytope_signed_dist( &pt1, &pt2 );
    if( !CHECK_COLCHK( zColChkEdgeTri3D, &edge, &tri1, d ) ) result_edgetri = false;
    /* triangle vs triangle */
    zTri3DCreate( &tri2, &v[3], &v[4], &v[5] );
    polytope_tri( &pt1, &v[3], &v[4], &v[5] );
    d = polytope_signed_dist( &pt1, &pt2 );
    if( !CHECK_COLCHK( zColChkTri3D, &tri1, &tri2, d ) ) result_tri = false;
    /* triangle vs axis-aligned box */
    vec3D_rand( &c1, 1 );
    for( k=0; k<3; k++ ) h1[k] = zRandF(0.5,2);
    zAABox3DCreate( &ab1, c1.c.x-h1[0], c1.c.y-h1[1], c1.c.z-h1[2], c1.c.x+h1[0], c1.c.y+h1[1], c1.c.z+h1[2] );
    polytope_box( &pt2, &c1, xyz, h1 );
    d = polytope_signed_dist( &pt1, &pt2 );
    if( !CHECK_COLCHK( zColChkTriAABox3D, &tri2, &ab1, d ) ) result_triaabox = false;
    /* axis-aligned boxes */
    vec3D_rand( &c2, 3 );
    for( k=0; k<3; k++ ) h2[k] = zRandF(0.5,2);
    zAABox3DCreate( &ab2, c2.c.x-h2[0], c2.c.y-h2[1], c2.c.z-h2[2], c2.c.x+h2[0], c2.c.y+h2[1], c2.c.z+h2[2] );
    polytope_box( &pt1, &c2, xyz, h2 );
    d = polytope_signed_dist( &pt1, &pt2 );
    if( !CHECK_COLCHK( zColChkAABox3D, &ab1, &ab2, d ) ) result_aabox = false;
    /* oriented boxes */
    attitude_rand( a1 );
    attitude_rand( a2 );
    zBox3DCreate( &b1, &c1, &a1[0], &a1[1], &a1[2], 2*h1[0], 2*h1[1], 2*h1[2] );
    zBox3DCreate( &b2, &c2, &a2[0], &a2[1], &a2[2], 2*h2[0], 2*h2[1], 2*h2[2] );
    polytope_box( &pt1, &c1, a1, h1 );
    polytope_box( &pt2, &c2, a2, h2 );
    d = polytope_signed_dist( &pt1, &pt2 );
    if( !CHECK_COLCHK( zColChkBox3D, &b1, &b2, d ) ) result_box = false;
    /* polyhedra */
    if( i % 10 == 0 ){
      zVec3DDataAssignArrayDirect( &data, pt1.v, 8 );
      zVec3DDataConvexHull( &data, &ph1 );
      zVec3DDataDestroy( &data );
      zVec3DDataAssignArrayDirect( &data, pt2.v, 8 );
      zVec3DDataConvexHull( &data, &ph2 );
      zVec3DDataDestroy( &data );
      if( !zColChkPH3D( &ph1, &ph2, d + SD_TOL, NULL, NULL ) || zColChkPH3D( &ph1, &ph2, d - SD_TOL, NULL, NULL ) ) result_ph = false;
      if( fabs( d ) > SD_TOL && zColChkPH3D( &ph1, &ph2, 0, NULL, NULL ) != ( d < 0 ) ) result_ph = false;
      zPH3DDestroy( &ph1 );
      zPH3DDestroy( &ph2 );
    }
  }
  zAssert( zColChkEdgeTri3D (signed distance), result_edgetri );
  zAssert( zColChkTri3D (signed distance), result_tri );
  zAssert( zColChkTriAABox3D (signed distance), result_triaabox );
  zAssert( zColChkAABox3D (signed distance), result_aabox );
  zAssert( zColChkBox3D (signed distance), result_box );
  zAssert( zColChkPH3D (signed distance), result_ph );
}

int main(void)
{
  zRandInit();
  assert_intersect_plane();
  assert_colchk_plane();
  assert_colchk_tri();
  assert_colchk_tri_scale();
  assert_intersect_edge_plane();
  assert_intersect_tri();
  assert_colchk_vec3D_data();
  assert_colchk_ph();
  assert_colchk_ph_tiny();
  assert_colchk_signed_dist();
  assert_intersect_ph_box();
  assert_intersect_ph_status();
  assert_intersect_ph_flat();
  assert_intersect_ph_thin();
  assert_intersect_ph_tilt();
  assert_intersect_ph_random();
  return 0;
}
