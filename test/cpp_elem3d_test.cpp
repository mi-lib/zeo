#include <zeo/zeo_elem3d.h>

#define N 100

void vec_gen_rand(zVec3D &v)
{
  v.create( zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
}

bool vec_is_near(const zVec3D &v1, const zVec3D &v2)
{
  return zVec3DDist( &v1, &v2 ) < 1e-6;
}

void assert_line3d(void)
{
  zVec3D p1, p2, p, q, r;
  bool result = true;

  zLine3D line;
  if( line.origin != ZVEC3DZERO || !vec_is_near( line.direction, { 1, 0, 0 } ) || line.init() != &line ) result = false;
  for( int i=0; i<N; i++ ){
    vec_gen_rand( p1 );
    vec_gen_rand( p2 );
    vec_gen_rand( p );
    if( line.create( &p1, p2 ) != &line || line.origin != &p1 || line.create( &p1, &p2 ) != &line ) result = false;
    if( line.createTwoPoints( &p1, &p2 ) != &line || !line.pointIsOn( p1 ) || !line.pointIsOn( &p2, 1e-9 ) ) result = false;
    if( line.point( 2, &q ) != &q || !vec_is_near( q, line.point( 2 ) ) || !line.pointIsOn( q, 1e-9 ) ) result = false;
    if( line.projPoint( p, &q ) != &q || line.projPoint( &p, &r ) != &r || !vec_is_near( q, r ) ) result = false;
    if( !zIsTol( zVec3DDist( &p, &q ) - line.distanceFromPoint( p ), 1e-9 ) ||
        line.distanceFromPoint( &p ) != line.distanceFromPoint( p ) ) result = false;
  }
  zAssert( C++::zLine3D, result );

  zVec3D o1{ 5, 0, 0 }, o2{ 0, 5, 2 };
  zLine3D line1, line2, perp;
  line1.create( &o1, { 1, 0, 0 } );
  line2.create( &o2, { 0, 1, 0 } );
  line1.commonPerpEnd( line2, &p1, &p2 );
  line1.commonPerpEnd( &line2, &q, &r );
  zAssert( C++::zLine3D::commonPerpEnd + commonPerp + distanceFromLine,
    vec_is_near( p1, { 0, 0, 0 } ) && vec_is_near( p2, { 0, 0, 2 } ) && vec_is_near( p1, q ) && vec_is_near( p2, r ) &&
    line1.commonPerp( line2, &p, &perp ) == &perp && perp.origin == &p && zIsTiny( fabs( perp.direction.c.z ) - 1 ) &&
    zIsTiny( line1.distanceFromLine( line2 ) - 2 ) && zIsTiny( line1.distanceFromLine( &line2 ) - 2 ) );
}

void assert_edge3d(void)
{
  zVec3D v1{ 0, 0, 0 }, v2{ 4, 3, 0 }, p, cp;
  double d;
  bool result = true;

  zEdge3D edge;
  if( edge.vert[0] != ZVEC3DZERO || edge.vert[1] != ZVEC3DZERO || edge.init() != &edge ) result = false;
  if( edge.create( &v1, &v2 ) != &edge || edge.vert[0] != &v1 || edge.vert[1] != &v2 || !zIsTiny( edge.len() - 5 ) ) result = false;
  if( !vec_is_near( edge.dir(), { 0.8, 0.6, 0 } ) || !zIsTiny( edge.dir( &p ) - 5 ) || !vec_is_near( p, edge.dir() ) ) result = false;
  if( edge.contigVert( { 5, 5, 0 } ) != &v2 || edge.contigVert( &v1, &d ) != &v1 || d != 0 ) result = false;
  if( !edge.pointIsOn( { 2, 1.5, 0 } ) || edge.pointIsOn( { 8, 6, 0 } ) || !edge.pointIsOn( &v2 ) ) result = false;
  for( int i=0; i<N; i++ ){
    vec_gen_rand( p );
    d = edge.closest( p, &cp );
    if( d != zEdge3DClosest( &edge, &p, &cp ) || d != edge.closest( &p, &cp ) || !zIsTol( zVec3DDist( &p, &cp ) - d, 1e-9 ) ||
        d != edge.distanceFromPoint( p ) || d != edge.distanceFromPoint( &p ) || !edge.pointIsOn( cp, 1e-9 ) ) result = false;
  }
  v2.create( 8, 6, 0 );
  if( edge.calcVec() != &edge.vec || !zIsTiny( edge.len() - 10 ) ) result = false;
  zAssert( C++::zEdge3D, result );
}

void assert_plane3d(void)
{
  zVec3D o{ 0, 0, 1 }, n{ 0, 0, 2 }, p, cp;
  bool result = true;

  zPlane3D plane;
  if( plane.origin != ZVEC3DZERO || !vec_is_near( plane.norm, { 0, 0, 1 } ) || plane.init() != &plane ) result = false;
  if( plane.create( &o, n ) != &plane || plane.origin != &o || plane.create( &o, &n ) != &plane || !vec_is_near( plane.norm, { 0, 0, 1 } ) ) result = false;
  if( plane.create( &o, { 0, 0, 0 } ) || !plane.create( &o, n ) ) result = false;
  for( int i=0; i<N; i++ ){
    vec_gen_rand( p );
    if( !zIsTiny( plane.distanceFromPoint( p ) - ( p.c.z - 1 ) ) || plane.distanceFromPoint( &p ) != plane.distanceFromPoint( p ) ) result = false;
    if( !zIsTiny( plane.projPoint( p, &cp ) - ( p.c.z - 1 ) ) || !vec_is_near( cp, { p.c.x, p.c.y, 1 } ) || !plane.pointIsOn( cp ) ||
        plane.projPoint( &p, &cp ) != plane.projPoint( p, &cp ) || !plane.pointIsOn( &cp, 1e-9 ) ) result = false;
  }
  if( plane.pointIsOn( { 0, 0, 2 } ) ) result = false;
  zAssert( C++::zPlane3D, result );
}

void assert_tri3d(void)
{
  zVec3D v1{ 0, 0, 0 }, v2{ 4, 0, 0 }, v3{ 0, 3, 0 }, p, cp;
  zPlane3D plane;
  zMat3D inertia, inertia_c;
  double d;
  bool result = true;

  zTri3D tri, flipped;
  if( tri.vert(0) || tri.vert(1) || tri.vert(2) || !zVec3DIsTiny( &tri.norm ) || tri.init() != &tri ) result = false;
  if( tri.create( &v1, &v2, &v3 ) != &tri || tri.vert(1) != &v2 || tri.vertNext(2) != &v1 || !vec_is_near( tri.norm, { 0, 0, 1 } ) ) result = false;
  if( flipped.createFlip( &v1, &v2, &v3 ) != &flipped || !vec_is_near( flipped.norm, { 0, 0, -1 } ) ) result = false;
  if( tri.flip( flipped ) != &flipped || !vec_is_near( flipped.norm, { 0, 0, -1 } ) ) result = false;
  if( flipped.flip() != &flipped || !vec_is_near( flipped.norm, { 0, 0, 1 } ) || tri.flip( &flipped ) != &flipped || !vec_is_near( tri.norm, { 0, 0, 1 } ) ) result = false;
  if( !zIsTiny( tri.area() - 6 ) || tri.isDegenerate() || !tri.isDegenerate( 3 ) || tri.calcNorm() != &tri.norm ) result = false;
  zAssert( C++::zTri3D (construction), result );
  zAssert( C++::zTri3D (centers), vec_is_near( tri.barycenter(), { 4.0/3, 1, 0 } ) && vec_is_near( tri.circumcenter(), { 2, 1.5, 0 } ) &&
    vec_is_near( tri.incenter(), { 1, 1, 0 } ) && vec_is_near( tri.orthocenter(), { 0, 0, 0 } ) &&
    tri.barycenter( &p ) == &p && tri.circumcenter( &p ) == &p && tri.incenter( &p ) == &p && tri.orthocenter( &p ) == &p );
  result = tri.contigVert( { 5, 0, 0 } ) == &v2 && tri.contigVert( &v3, &d ) == &v3 && d == 0;
  for( int i=0; i<N; i++ ){
    vec_gen_rand( p );
    d = tri.closest( p, &cp );
    if( d != zTri3DClosest( &tri, &p, &cp ) || d != tri.closest( &p, &cp ) || d != tri.distanceFromPoint( p ) || d != tri.distanceFromPoint( &p ) ) result = false;
    if( tri.pointIsInside( p, 1 ) != ( d < 1 ) || tri.pointIsInside( &p, 1 ) != ( d < 1 ) || !tri.pointIsInside( cp, 1e-9 ) ) result = false;
    d = zTri3DSignedDistFromPoint( &tri, &p );
    if( d != tri.signedDistanceFromPoint( p ) || d != tri.signedDistanceFromPoint( &p ) ||
        !zIsTol( d - tri.signedClosest( p, &cp ), 1e-9 ) || !zIsTol( d - tri.signedClosest( &p, &cp ), 1e-9 ) ) result = false;
  }
  zAssert( C++::zTri3D (distance from a point), result );
  plane = tri.toPlane3D();
  result = plane.origin == &v1 && vec_is_near( plane.norm, tri.norm ) && tri.toPlane3D( &plane ) == &plane;
  p.create( 7, 8, 9 );
  if( !zIsTiny( tri.distanceFromPointToPlane( p ) - 9 ) || !zIsTiny( tri.distanceFromPointToPlane( &p ) - 9 ) ||
      !zIsTiny( tri.projPoint( p, &cp ) - 9 ) || !vec_is_near( cp, { 7, 8, 0 } ) || !zIsTiny( tri.projPoint( &p, &cp ) - 9 ) ||
      !tri.pointIsOnPlane( cp ) || tri.pointIsOnPlane( &p ) ) result = false;
  zAssert( C++::zTri3D (relation to the plane), result );
  result = zIsTiny( tri.coneVolume( p ) + 18 ) && zIsTiny( tri.coneVolume( &p ) + 18 ) &&
    tri.coneBarycenter( p, &cp ) == &cp && vec_is_near( cp, { 11.0/4, 11.0/4, 9.0/4 } ) && tri.coneBarycenter( &p, &cp ) == &cp;
  v1.create( 0, 0, 1 );
  v2.create( 1, 0, 0 );
  v3.create( 0, 1, 0 );
  tri.create( &v1, &v2, &v3 );
  zTri3DConeInertia( &tri, 2, &inertia_c );
  if( tri.coneInertia( 2, &inertia ) != &inertia || !zMat3DMatch( &inertia, &inertia_c ) ) result = false;
  zAssert( C++::zTri3D (cone), result );
}

void assert_tetra3d(void)
{
  zVec3D v[] = { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }, p, cp, cp_c;
  zTri3D tri;
  zMat3D inertia, inertia_c;
  double d;
  bool result = true;

  zTetra3D tetra;
  if( tetra.vert(0) || tetra.vert(1) || tetra.vert(2) || tetra.vert(3) || tetra.init() != &tetra ) result = false;
  if( tetra.create( &v[0], &v[1], &v[2], &v[3] ) != &tetra || tetra.vert(3) != &v[3] ) result = false;
  if( tetra.face( 0, &tri ) != &tri || tetra.face( 3, tri ) != &tri || !vec_is_near( tri.norm, { 0, 0, -1 } ) ||
      !vec_is_near( tetra.face(1).norm, { -1, 0, 0 } ) ) result = false;
  if( !zIsTiny( tetra.signedVolume() - 1.0/6 ) || !zIsTiny( tetra.volume() - 1.0/6 ) ||
      tetra.isDegenerate() || !tetra.isDegenerate( 0.6 ) || tetra.isDegenerate( 0.5 ) ) result = false;
  zAssert( C++::zTetra3D (construction), result );
  d = 1 / ( 3 + sqrt(3) );
  zAssert( C++::zTetra3D (centers), vec_is_near( tetra.barycenter(), { 0.25, 0.25, 0.25 } ) &&
    vec_is_near( tetra.circumcenter(), { 0.5, 0.5, 0.5 } ) && vec_is_near( tetra.incenter(), { d, d, d } ) &&
    tetra.barycenter( &p ) == &p && tetra.circumcenter( &p ) == &p && tetra.incenter( &p ) == &p );
  result = tetra.contigVert( { 5, 0, 0 } ) == &v[1] && tetra.contigVert( &v[2], &d ) == &v[2] && d == 0;
  for( int i=0; i<N; i++ ){
    p.create( zRandF(-1,1), zRandF(-1,1), zRandF(-1,1) );
    d = zTetra3DClosest( &tetra, &p, &cp_c );
    if( d != tetra.closest( p, &cp ) || !zVec3DMatch( &cp, &cp_c ) || d != tetra.closest( &p, &cp ) || d != tetra.distanceFromPoint( p ) || d != tetra.distanceFromPoint( &p ) ) result = false;
    d = zTetra3DSignedClosest( &tetra, &p, &cp_c );
    if( d != tetra.signedClosest( p, &cp ) || !zVec3DMatch( &cp, &cp_c ) || d != tetra.signedClosest( &p, &cp ) || d != tetra.signedDistanceFromPoint( p ) ||
        d != tetra.signedDistanceFromPoint( &p ) || tetra.pointIsInside( p, 0.1 ) != ( d < 0.1 ) || tetra.pointIsInside( &p ) != ( d < zTOL ) ) result = false;
  }
  zAssert( C++::zTetra3D (distance from a point), result );
  zTetra3DBaryInertia( &tetra, 2, &inertia_c );
  result = tetra.baryInertia( 2, &inertia ) == &inertia && zMat3DMatch( &inertia, &inertia_c ) &&
    tetra.baryInertiaMass( 2 * tetra.volume(), &inertia ) == &inertia && zMat3DMatch( &inertia, &inertia_c );
  zAssert( C++::zTetra3D (inertia), result );
}

void assert_aabox3d(void)
{
  zVec3D p, cp;
  double d, dmin, dmax;
  bool result = true;

  zAABox3D src, dest;
  if( src.create( { 1, 2, 3 }, 2, 4, 6 ) != &src || !vec_is_near( src.min, { 0, 0, 0 } ) || !vec_is_near( src.max, { 2, 4, 6 } ) ) result = false;
  if( src.expand( 2, dest ) != &dest || !vec_is_near( dest.min, { -1, -2, -3 } ) || !vec_is_near( dest.max, { 3, 6, 9 } ) ||
      !vec_is_near( src.max, { 2, 4, 6 } ) || src.expand( 1, &dest ) != &dest || !( src == dest ) ||
      dest.expand( 2 ) != &dest || dest.expand( 0.5, dest ) != &dest || !vec_is_near( dest.max, src.max ) ) result = false;
  if( dest.enlarge( { 5, 0, 0 } ) != &dest || dest.xMax() != 5 || dest.merge( src, src ) != &dest || !( src == dest ) ) result = false;
  for( int i=0; i<N; i++ ){
    vec_gen_rand( p );
    d = src.closest( p, &cp );
    if( d != src.closest( &p, &cp ) || !zIsTol( zVec3DDist( &p, &cp ) - d, 1e-9 ) || src.distanceFromPoint( p ) != src.distanceFromPoint( &p ) ||
        src.signedDistanceFromPoint( p ) != src.signedDistanceFromPoint( &p ) || src.pointIsInside( p, 1 ) != src.pointIsInside( &p, 1 ) ) result = false;
  }
  zPlane3D plane;
  src.distRangeFromPlane( plane, &dmin, &dmax );
  if( dmin != 0 || dmax != 6 ) result = false;
  zAssert( C++::zAABox3D, result );

  zBox3D box = src.toBox3D(), box2;
  zAssert( C++::zAABox3D::toBox3D, vec_is_near( *box.center(), { 1, 2, 3 } ) && box.depth() == 2 && box.width() == 4 && box.height() == 6 &&
    src.toBox3D( &box2 ) == &box2 && box2.toAABox3D() == src );
}

void assert_box3d(void)
{
  zVec3D p, pm, cp;
  zFrame3D frame;
  bool result = true;

  zBox3D src, dest;
  if( src.create( { 1, 2, 3 }, { 1, 1, 0 }, { -1, 1, 0 }, { 0, 0, 1 }, 2, 4, 6 ) != &src || !vec_is_near( *src.center(), { 1, 2, 3 } ) ||
      !vec_is_near( *src.axis( zX ), { sqrt(0.5), sqrt(0.5), 0 } ) ) result = false;
  zFrame3DFromPosZYX( &frame, 1, 2, 3, 0.4, 0.5, 0.6 );
  for( int i=0; i<N; i++ ){
    vec_gen_rand( p );
    pm.create( p.c.x, -p.c.y, p.c.z );
    if( src.mirror( dest ) != &dest || !zIsTol( dest.signedDistanceFromPoint( pm ) - src.signedDistanceFromPoint( p ), 1e-9 ) ||
        zVec3DGrassmannProd( dest.axis( zX ), dest.axis( zY ), dest.axis( zZ ) ) < 0 ) result = false;
    pm.create( -p.c.x, p.c.y, p.c.z );
    if( src.mirror( &dest, zX ) != &dest || !zIsTol( dest.signedDistanceFromPoint( &pm ) - src.signedDistanceFromPoint( &p ), 1e-9 ) ) result = false;
    if( src.xform( frame, dest ) != &dest || dest.xformInv( frame, dest ) != &dest ||
        !zIsTol( dest.closest( p, &cp ) - src.distanceFromPoint( p ), 1e-9 ) || dest.pointIsInside( p, 1 ) != dest.pointIsInside( &p, 1 ) ) result = false;
  }
  if( dest.create( { 1, 2, 3 }, 1, 1, 1 ) != &dest || dest.volume() != 1 || dest.init() != &dest || dest.volume() != 0 ) result = false;
  zAssert( C++::zBox3D, result );
}

void assert_sphere3d(void)
{
  zVec3D p, pm, cp;
  zFrame3D frame;
  double d;
  bool result;

  zSphere3D src, dest;
  result = src.from2( { 0, 0, 0 }, { 2, 0, 0 } ) == &src && vec_is_near( src.center, { 1, 0, 0 } ) && zIsTiny( src.radius - 1 ) &&
    src.from3( { 0, 0, 0 }, { 4, 0, 0 }, { 0, 3, 0 } ) == &src && vec_is_near( src.center, { 2, 1.5, 0 } ) && zIsTiny( src.radius - 2.5 ) &&
    src.from4( { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } ) == &src && vec_is_near( src.center, { 0, 0, 0 } ) && zIsTiny( src.radius - 1 ) &&
    !src.from3( { 0, 0, 0 }, { 1, 0, 0 }, { 2, 0, 0 } ) && zIsTiny( src.radius - 1 );
  zAssert( C++::zSphere3D::from2 + from3 + from4, result );

  result = src.create( { 1, 2, 3 }, 4 ) == &src;
  zFrame3DFromPosZYX( &frame, 1, 2, 3, 0.4, 0.5, 0.6 );
  for( int i=0; i<N; i++ ){
    vec_gen_rand( p );
    pm.create( p.c.x, -p.c.y, p.c.z );
    d = src.signedDistanceFromPoint( p );
    if( !zIsTol( zVec3DDist( &p, &src.center ) - 4 - d, 1e-9 ) || !zIsTol( src.closest( p, &cp ) - zMax( d, 0 ), 1e-9 ) ||
        !zIsTol( src.distanceFromPoint( p ) - zMax( d, 0 ), 1e-9 ) || src.pointIsInside( p, 0 ) != ( d < 0 ) ) result = false;
    if( src.mirror( dest ) != &dest || !zIsTol( dest.signedDistanceFromPoint( pm ) - d, 1e-9 ) || src.mirror( &dest, zY ) != &dest ) result = false;
    if( src.xform( frame, dest ) != &dest || dest.xformInv( frame, dest ) != &dest || !vec_is_near( dest.center, src.center ) ) result = false;
  }
  zAssert( C++::zSphere3D, result );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_line3d();
  assert_edge3d();
  assert_plane3d();
  assert_tri3d();
  assert_tetra3d();
  assert_aabox3d();
  assert_box3d();
  assert_sphere3d();
  return 0;
}
