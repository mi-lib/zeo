#include <zeo/zeo.h>

#define N 100

void vec_rand(zVec3D &v, double r)
{
  v.create( zRandF(-r,r), zRandF(-r,r), zRandF(-r,r) );
}

bool same(const zVec3D &v1, const zVec3D &v2)
{
  return zVec3DMatch( &v1, &v2 );
}

bool same_points(const zVec3D ip1[], int n1, const zVec3D ip2[], int n2)
{
  if( n1 != n2 ) return false;
  for( int i=0; i<n1; i++ )
    if( !same( ip1[i], ip2[i] ) ) return false;
  return true;
}

void assert_misc(void)
{
  zAssert( C++::zeo (axis and direction),
    strcmp( zeo::axisStr( zYA ), zAxisStr( zYA ) ) == 0 && zeo::axisFromStr( "azim" ) == zZA &&
    strcmp( zeo::dirStr( ZEO_DIR_UP ), zDirStr( ZEO_DIR_UP ) ) == 0 && zeo::dirFromStr( zDirStr( ZEO_DIR_LEFT ) ) == ZEO_DIR_LEFT && zeo::dirRev( ZEO_DIR_RIGHT ) == ZEO_DIR_LEFT );
}

void assert_triangulate(void)
{
  zVec3DArray array( 5 );
  zLoop3D loop;
  zTri3DList tl;
  bool result = true;

  for( int i=0; i<5; i++ )
    array[i]->create( cos(0.4*zPI*i), sin(0.4*zPI*i), 1 );
  loop.fromArray( &array );
  for( int i=0; i<2; i++ ) /* the output is reused */
    if( zeo::triangulate( &array, &tl ) != 3 || zListSize(&tl) != 3 || zeo::triangulate( &loop, &tl ) != 3 || zListSize(&tl) != 3 ) result = false;
  zAssert( C++::zeo::triangulate, result );
}

void assert_ave_rate(void)
{
  zVec3D v1, v2, r1, r2;
  zVec6D u1, u2, s1, s2;
  zEP e1, e2, d1, d2;

  vec_rand( v1, 1 ); vec_rand( v2, 1 );
  for( int i=0; i<6; i++ ){ u1.e[i] = zRandF(-1,1); u2.e[i] = zRandF(-1,1); }
  zAA2EP( &v1, &e1 ); zAA2EP( &v2, &e2 );
  zVec3DAveRate( &v1, &v2, 0.1, &r1 );
  zVec6DAveRate( &u1, &u2, 0.1, &s1 );
  zEPAveRate( &e1, &e2, 0.1, &d1 );
  zAssert( C++::zeo::vec3D::aveRate + vec6D::aveRate + ep::aveRate,
    zeo::vec3D::aveRate( &v1, &v2, 0.1, &r2 ) == &r2 && same( r1, r2 ) &&
    zeo::vec6D::aveRate( &u1, &u2, 0.1, &s2 ) == &s2 && zVec6DMatch( &s1, &s2 ) &&
    zeo::ep::aveRate( &e1, &e2, 0.1, &d2 ) == &d2 && memcmp( &d1, &d2, sizeof(zEP) ) == 0 );
}

void assert_rot(void)
{
  zVec3D w, e, r1, r2;
  zEP ep, p1, p2;
  double sa, ca, sb, cb;
  bool result = true;

  e.create( 0.3, 0.5, -0.7 );
  vec_rand( w, 1 );
  zSinCos( e.e[0], &sa, &ca ); zSinCos( e.e[1], &sb, &cb );
  if( !same( *zeo::rot::zyxVelToAngVel( &w, &e, &r1 ), *zZYXVelToAngVel( &w, &e, &r2 ) ) ) result = false;
  if( !same( *zeo::rot::zyxVelToAngVel( &w, sa, ca, sb, cb, &r1 ), *zZYXVelToAngVelSC( &w, sa, ca, sb, cb, &r2 ) ) ) result = false;
  if( !same( *zeo::rot::angVelToZYXVel( &w, &e, &r1 ), *zAngVelToZYXVel( &w, &e, &r2 ) ) ) result = false;
  if( !same( *zeo::rot::angVelToZYXVel( &w, sa, ca, sb, cb, &r1 ), *zAngVelToZYXVelSC( &w, sa, ca, sb, cb, &r2 ) ) ) result = false;
  if( !same( *zeo::rot::zyzVelToAngVel( &w, &e, &r1 ), *zZYZVelToAngVel( &w, &e, &r2 ) ) ) result = false;
  if( !same( *zeo::rot::zyzVelToAngVel( &w, sa, ca, sb, cb, &r1 ), *zZYZVelToAngVelSC( &w, sa, ca, sb, cb, &r2 ) ) ) result = false;
  if( !same( *zeo::rot::angVelToZYZVel( &w, &e, &r1 ), *zAngVelToZYZVel( &w, &e, &r2 ) ) ) result = false;
  if( !same( *zeo::rot::angVelToZYZVel( &w, sa, ca, sb, cb, &r1 ), *zAngVelToZYZVelSC( &w, sa, ca, sb, cb, &r2 ) ) ) result = false;
  zAA2EP( &e, &ep );
  if( memcmp( zeo::rot::angVelToEPVel( &w, &ep, &p1 ), zAngVel2EPVel( &w, &ep, &p2 ), sizeof(zEP) ) != 0 ) result = false;
  if( !same( *zeo::rot::epVelToAngVel( &p1, &ep, &r1 ), *zEPVel2AngVel( &p1, &ep, &r2 ) ) ) result = false;
  if( !same( *zeo::rot::cascadeAA( &w, &e, &r1 ), *zAACascade( &w, &e, &r2 ) ) ) result = false;
  if( !same( *zeo::rot::errorAA( &w, &e, &r1 ), *zAAError( &w, &e, &r2 ) ) ) result = false;
  zAssert( C++::zeo::rot, result );
}

void assert_optic(void)
{
  zAssert( C++::zeo::optic,
    zeo::optic::shininessToRoughness( 20 ) == zShininessToRoughness( 20 ) && zeo::optic::roughnessToShininess( 0.3 ) == zRoughnessToShininess( 0.3 ) &&
    zeo::optic::iorToReflectivity( 1.5 ) == zIORToReflectivity( 1.5 ) && zeo::optic::reflectivityToIOR( 0.04 ) == zReflectivityToIOR( 0.04 ) );
}

void assert_col_element(void)
{
  zVec3D v[6], p, n, ip1[16], ip2[16];
  zEdge3D edge;
  zPlane3D plane, plane2;
  zLine3D line1, line2;
  zTri3D tri1, tri2;
  zAABox3D box1, box2, boxcol1, boxcol2;
  zBox3D b1, b2;
  zSphere3D sphere;
  double m;
  bool result = true, result_box = true;

  for( int i=0; i<N; i++ ){
    for( int j=0; j<6; j++ ) vec_rand( v[j], 3 );
    vec_rand( p, 1 ); vec_rand( n, 1 );
    edge.create( &v[0], &v[1] );
    plane.create( &p, &n );
    plane2.create( &v[0], &v[1] );
    tri1.create( &v[0], &v[1], &v[2] );
    tri2.create( &v[3], &v[4], &v[5] );
    m = zRandF(-0.5,0.5);
    if( zeo::col::check( &edge, &plane, m ) != zColChkEdgePlane3D( &edge, &plane, m ) ||
        zeo::col::check( &tri1, &plane, m ) != zColChkTriPlane3D( &tri1, &plane, m ) ||
        zeo::col::check( &edge, &tri2, m ) != zColChkEdgeTri3D( &edge, &tri2, m ) ||
        zeo::col::check( &tri1, &tri2, m ) != zColChkTri3D( &tri1, &tri2, m ) ) result = false;
    if( !same_points( ip1, zeo::col::intersect( &edge, &plane, ip1 ), ip2, zIntersectEdgePlane3D( &edge, &plane, ip2 ) ) ||
        !same_points( ip1, zeo::col::intersect( &tri1, &plane, ip1 ), ip2, zIntersectTriPlane3D( &tri1, &plane, ip2 ) ) ||
        !same_points( ip1, zeo::col::intersect( &edge, &tri2, ip1 ), ip2, zIntersectEdgeTri3D( &edge, &tri2, ip2 ) ) ||
        !same_points( ip1, zeo::col::intersect( &tri1, &tri2, ip1 ), ip2, zIntersectTri3D( &tri1, &tri2, ip2 ) ) ) result = false;
    if( zeo::col::intersect( &plane, &plane2, &ip1[0], &line1 ) != zIntersectPlane3D( &plane, &plane2, &ip2[0], &line2 ) ||
        !same( ip1[0], ip2[0] ) || !same( line1.direction, line2.direction ) ) result = false;

    zAABox3DCreate( &box1, -1, -1, -1, 1, 1, 1 );
    zAABox3DCreate( &box2, v[5].c.x, v[5].c.y, v[5].c.z, v[5].c.x+2, v[5].c.y+2, v[5].c.z+2 );
    zBox3DCreateAlign( &b1, &p, 1, 2, 3 );
    zBox3DCreateAlign( &b2, &v[5], 3, 2, 1 );
    zSphere3DCreate( &sphere, &v[4], 1, 0 );
    if( zeo::col::check( &plane, &box2, m ) != zColChkPlaneAABox3D( &plane, &box2, m ) ||
        zeo::col::check( &tri1, &box2, m ) != zColChkTriAABox3D( &tri1, &box2, m ) ||
        zeo::col::check( &box1, &box2, m ) != zColChkAABox3D( &box1, &box2, m ) ||
        zeo::col::check( &b1, &b2, m ) != zColChkBox3D( &b1, &b2, m ) ||
        zeo::col::check( &sphere, &box2, m ) != zColChkSphereAABox3D( &sphere, &box2, m ) ||
        zeo::col::check( &sphere, &b2, m ) != zColChkSphereBox3D( &sphere, &b2, m ) ) result_box = false;
    if( !same_points( ip1, zeo::col::intersect( &plane, &box1, ip1 ), ip2, zIntersectPlaneAABox3D( &plane, &box1, ip2 ) ) ||
        !same_points( ip1, zeo::col::intersect( &tri1, &box1, ip1 ), ip2, zIntersectTriAABox3D( &tri1, &box1, ip2 ) ) ) result_box = false;
    if( ( zeo::col::intersect( &box1, &box2, &boxcol1 ) == &boxcol1 ) != ( zIntersectAABox3D( &box1, &box2, &boxcol2 ) == &boxcol2 ) ) result_box = false;
    else
    if( zColChkAABox3D( &box1, &box2, 0 ) && ( !same( boxcol1.min, boxcol2.min ) || !same( boxcol1.max, boxcol2.max ) ) ) result_box = false;
  }
  zAssert( C++::zeo::col::check + intersect (elements), result );
  zAssert( C++::zeo::col::check + intersect (boxes), result_box );
}

void assert_col_hull(void)
{
  zVec3DData data1( N ), data2( N ), data3( N );
  zVec3DArray array1( N ), array2( N );
  zVec3D v, p1, p2, q1, q2;
  zPH3D ph1, ph2, ph3, phcol;
  zAABox3D box;
  double d1, d2;
  bool result = true, result_ph = true;

  for( int i=0; i<N; i++ ){
    vec_rand( v, 1 ); data1.add( v ); *array1[i] = v;
    vec_rand( v, 1 ); v.c.x += 0.5; data2.add( v ); *array2[i] = v;
    v.c.x += 5; data3.add( v );
  }
  if( !zeo::col::check( &data1, &data2, 0 ) || zeo::col::check( &data1, &data3, 0, &p1, &p2 ) || !zeo::col::check( &data1, &data3, 10 ) ||
      !zeo::col::check( zArrayBuf(&array1), N, zArrayBuf(&array2), N, 0 ) ) result = false;
  if( !zeo::col::gjk( &data1, &data2, &p1, &p2 ) || zeo::col::gjk( &data1, &data3, &p1, &p2 ) || zGJK( &data1, &data3, &q1, &q2 ) ||
      !same( p1, q1 ) || !same( p2, q2 ) ) result = false;
  v.create( 10, 0, 0 );
  if( zeo::col::gjkPoint( &data1, &v, &p1 ) || zGJKPoint( &data1, &v, &q1 ) || !same( p1, q1 ) ) result = false;
  if( zeo::col::gjkDepth( &data1, &data2, &p1, &p2 ) != zGJKDepth( &data1, &data2, &q1, &q2 ) || !same( p1, q1 ) || !same( p2, q2 ) ) result = false;
  if( !zeo::col::gjkIsPenetrated( &data1, &data2, 0.01 ) || zeo::col::gjkIsPenetrated( &data1, &data3, 0.01 ) ) result = false;
  if( !zeo::col::mpr( &data1, &data2 ) || zeo::col::mpr( &data1, &data3 ) ) result = false;
  if( !zeo::col::mprDepth( &data1, &data2, &d1, &p1, &p2 ) || !zMPRDepth( &data1, &data2, &d2, &q1, &q2 ) || d1 != d2 || !same( p1, q1 ) ) result = false;
  zAssert( C++::zeo::col (sets of points), result );

  zVec3DDataConvexHull( &data1, &ph1 );
  zVec3DDataConvexHull( &data2, &ph2 );
  zVec3DDataConvexHull( &data3, &ph3 );
  if( !zeo::col::check( &ph1, &ph2, 0 ) || zeo::col::check( &ph1, &ph3, 0, &p1, &p2 ) ) result_ph = false;
  for( int i=0; i<2; i++ ){ /* the output is reused */
    if( zeo::col::intersect( &ph1, &ph2, &phcol ) != &phcol || phcol.volume() <= 0 || phcol.volume() >= ph1.volume() ) result_ph = false;
    if( zeo::col::intersectStatus( &ph1, &ph2, &phcol ) != ZEO_INTERSECT_SOLID ) result_ph = false;
  }
  if( zeo::col::intersect( &ph1, &ph3, &phcol ) || phcol.numVert() != 0 ) result_ph = false;
  if( zeo::col::intersectBox( &ph1, &ph2, &box ) != &box || zeo::col::intersectBox( &ph1, &ph3, &box ) ) result_ph = false;
  zAssert( C++::zeo::col (polyhedra), result_ph );
}

void assert_col_pg(void)
{
  zVec2DData data1( N ), data2( N );
  zPG2D pg1, pg2, pgcol;
  bool result = true;

  for( int i=0; i<N; i++ ){
    data1.add( zVec2D( zRandF(-1,1), zRandF(-1,1) ) );
    data2.add( zVec2D( zRandF(-0.5,1.5), zRandF(-1,1) ) );
  }
  zeo::bv2d::convexHull( &data1, &pg1 );
  zeo::bv2d::convexHull( &data2, &pg2 );
  for( int i=0; i<2; i++ ) /* the output is reused */
    if( zeo::col::intersect( &pg1, &pg2, &pgcol ) != &pgcol || pgcol.numVert() < 3 ||
        zeo::col::intersectStatus( &pg1, &pg2, &pgcol ) != ZEO_INTERSECT_SOLID ) result = false;
  zAssert( C++::zeo::col::intersect + intersectStatus (polygons), result );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_misc();
  assert_triangulate();
  assert_ave_rate();
  assert_rot();
  assert_optic();
  assert_col_element();
  assert_col_hull();
  assert_col_pg();
  return 0;
}
