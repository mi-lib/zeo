#include <zeo/zeo_elem2d.h>

#define N 100

void vec_gen_rand(zVec2D &v)
{
  v.create( zRandF(-10,10), zRandF(-10,10) );
}

bool vec_is_near(const zVec2D &v1, const zVec2D &v2)
{
  return zVec2DDist( &v1, &v2 ) < 1e-6;
}

void assert_line2d(void)
{
  zVec2D p1, p2, p, q, r;
  bool result = true;

  zLine2D line;
  if( line.origin != ZVEC2DZERO || line.direction.c.x != 1 || line.direction.c.y != 0 || line.init() != &line ) result = false;
  for( int i=0; i<N; i++ ){
    vec_gen_rand( p1 );
    vec_gen_rand( p2 );
    vec_gen_rand( p );
    if( line.create( &p1, p2 ) != &line || line.origin != &p1 || line.create( &p1, &p2 ) != &line ) result = false;
    if( !zIsTiny( line.direction.norm() - 1 ) ) result = false;
    if( line.createTwoPoints( &p1, &p2 ) != &line || !line.pointIsOn( p1 ) || !line.pointIsOn( &p2, 1e-9 ) ) result = false;
    if( line.point( 2, &q ) != &q || !vec_is_near( q, line.point( 2 ) ) || !line.pointIsOn( q, 1e-9 ) ) result = false;
    if( line.projPoint( p, &q ) != &q || line.projPoint( &p, &r ) != &r || !vec_is_near( q, r ) ) result = false;
    if( !zIsTol( zVec2DDist( &p, &q ) - line.distanceFromPoint( p ), 1e-9 ) ||
        line.distanceFromPoint( &p ) != line.distanceFromPoint( p ) ) result = false;
  }
  zAssert( C++::zLine2D, result );

  zVec2D o1{ 0, 1 }, o2{ 2, 0 };
  zLine2D line1, line2;
  line1.create( &o1, { 1, 0 } );
  line2.create( &o2, { 0, 1 } );
  zAssert( C++::zLine2D::intersect, line1.intersect( line2, &p ) == &p && vec_is_near( p, { 2, 1 } ) &&
    line1.intersect( &line2, &q ) == &q && vec_is_near( q, p ) );
}

void assert_edge2d(void)
{
  zVec2D v1{ 0, 0 }, v2{ 4, 3 }, p, cp;
  double d;
  bool result = true;

  zEdge2D edge;
  if( edge.vert[0] != ZVEC2DZERO || edge.vert[1] != ZVEC2DZERO || edge.init() != &edge ) result = false;
  if( edge.create( &v1, &v2 ) != &edge || edge.vert[0] != &v1 || edge.vert[1] != &v2 || !zIsTiny( edge.len() - 5 ) ) result = false;
  if( !vec_is_near( edge.dir(), { 0.8, 0.6 } ) || !zIsTiny( edge.dir( &p ) - 5 ) || !vec_is_near( p, edge.dir() ) ) result = false;
  if( edge.contigVert( { 5, 5 } ) != &v2 || edge.contigVert( &v1, &d ) != &v1 || d != 0 ) result = false;
  if( !edge.pointIsOn( { 2, 1.5 } ) || edge.pointIsOn( { 8, 6 } ) || !edge.pointIsOn( &v2 ) ) result = false;
  for( int i=0; i<N; i++ ){
    vec_gen_rand( p );
    d = edge.closest( p, &cp );
    if( d != zEdge2DClosest( &edge, &p, &cp ) || d != edge.closest( &p, &cp ) || !zIsTol( zVec2DDist( &p, &cp ) - d, 1e-9 ) ||
        d != edge.distanceFromPoint( p ) || d != edge.distanceFromPoint( &p ) || !edge.pointIsOn( cp, 1e-9 ) ) result = false;
  }
  v2.create( 8, 6 );
  if( edge.calcVec() != &edge.vec || !zIsTiny( edge.len() - 10 ) ) result = false;
  zAssert( C++::zEdge2D, result );
}

void assert_tri2d(void)
{
  zVec2D v1{ 0, 0 }, v2{ 4, 0 }, v3{ 0, 3 }, p, cp;
  double d;
  bool result = true;

  zTri2D tri;
  if( tri.vert(0) || tri.vert(1) || tri.vert(2) || tri.init() != &tri ) result = false;
  if( tri.create( &v1, &v2, &v3 ) != &tri || tri.vert(1) != &v2 || tri.vertNext(2) != &v1 ) result = false;
  if( !zIsTiny( tri.area() - 6 ) || !zIsTiny( tri.signedArea() - 6 ) ) result = false;
  zAssert( C++::zTri2D (construction), result );
  zAssert( C++::zTri2D (centers), vec_is_near( tri.barycenter(), { 4.0/3, 1 } ) && vec_is_near( tri.circumcenter(), { 2, 1.5 } ) &&
    vec_is_near( tri.incenter(), { 1, 1 } ) && vec_is_near( tri.orthocenter(), { 0, 0 } ) &&
    tri.barycenter( &p ) == &p && tri.circumcenter( &p ) == &p && tri.incenter( &p ) == &p && tri.orthocenter( &p ) == &p );
  result = tri.contigVert( { 5, 0 } ) == &v2 && tri.contigVert( &v3, &d ) == &v3 && d == 0;
  for( int i=0; i<N; i++ ){
    vec_gen_rand( p );
    d = tri.closest( p, &cp );
    if( d != zTri2DClosest( &tri, &p, &cp ) || d != tri.closest( &p, &cp ) || d != tri.distanceFromPoint( p ) || d != tri.distanceFromPoint( &p ) ) result = false;
    d = tri.signedDistanceFromPoint( p );
    if( d != zTri2DSignedDistFromPoint( &tri, &p ) || d != tri.signedDistanceFromPoint( &p ) ||
        tri.pointIsInside( p, 0 ) != ( d < 0 ) || tri.pointIsInside( &p, 0 ) != ( d < 0 ) || tri.pointIsInside( p ) != ( d < zTOL ) ) result = false;
  }
  zAssert( C++::zTri2D (distance from a point), result );
}

void assert_disk2d(void)
{
  zVec2D p, cp;
  double d;
  bool result = true;

  zDisk2D disk;
  if( disk.radius != 0 || disk.create( 2 ) != &disk || disk.radius != 2 || !zVec2DIsTiny( &disk.center ) ) result = false;
  if( disk.from2( { 0, 0 }, { 2, 0 } ) != &disk || !vec_is_near( disk.center, { 1, 0 } ) || !zIsTiny( disk.radius - 1 ) ) result = false;
  if( disk.from3( { 0, 0 }, { 4, 0 }, { 0, 3 } ) != &disk || !vec_is_near( disk.center, { 2, 1.5 } ) || !zIsTiny( disk.radius - 2.5 ) ) result = false;
  if( disk.create( { 1, 2 }, 3 ) != &disk ) result = false;
  for( int i=0; i<N; i++ ){
    vec_gen_rand( p );
    d = disk.signedDistanceFromPoint( p );
    if( !zIsTol( zVec2DDist( &p, &disk.center ) - 3 - d, 1e-9 ) || d != disk.signedDistanceFromPoint( &p ) ||
        !zIsTol( disk.closest( p, &cp ) - zMax( d, 0 ), 1e-9 ) || !zIsTol( zVec2DDist( &p, &cp ) - zMax( d, 0 ), 1e-9 ) ||
        !zIsTol( disk.distanceFromPoint( p ) - zMax( d, 0 ), 1e-9 ) || disk.pointIsInside( p, 0 ) != ( d < 0 ) ) result = false;
  }
  zAssert( C++::zDisk2D, result );
}

void assert_ellips2d(void)
{
  zVec2D p, cp;
  double d;
  bool result = true;

  zEllips2D ellips;
  if( ellips.radius[0] != 0 || ellips.radius[1] != 0 || ellips.create( 2, 1 ) != &ellips ||
      !zIsTiny( ellips.signedDistanceFromPoint( { 3, 0 } ) - 1 ) || !zIsTiny( ellips.signedDistanceFromPoint( { 0, 0 } ) + 1 ) ) result = false;
  if( ellips.create( { 1, 2 }, 3, 4 ) != &ellips || !ellips.pointIsInside( { 1, 5.9 } ) || ellips.pointIsInside( { 4.1, 2 } ) ) result = false;
  for( int i=0; i<N; i++ ){
    vec_gen_rand( p );
    d = ellips.signedDistanceFromPoint( p );
    if( d != zEllips2DSignedDistFromPoint( &ellips, &p ) || ellips.closest( p, &cp ) != &cp || ellips.closest( &p, &cp ) != &cp ||
        !zIsTol( zVec2DDist( &p, &cp ) - zMax( d, 0 ), 1e-9 ) || !zIsTol( ellips.distanceFromPoint( p ) - zMax( d, 0 ), 1e-9 ) ||
        ellips.pointIsInside( &p, 0 ) != ( d < 0 ) ) result = false;
  }
  zAssert( C++::zEllips2D, result );
}

void assert_aabox2d(void)
{
  zVec2D p, cp;
  double d;
  bool result = true;

  zAABox2D src, dest;
  if( src.create( { 1, 2 }, 2, 4 ) != &src || !vec_is_near( src.min, { 0, 0 } ) || !vec_is_near( src.max, { 2, 4 } ) ) result = false;
  if( src.expand( 2, dest ) != &dest || !vec_is_near( dest.min, { -1, -2 } ) || !vec_is_near( dest.max, { 3, 6 } ) ||
      !vec_is_near( src.max, { 2, 4 } ) || src.expand( 1, &dest ) != &dest || !( src == dest ) ) result = false;
  if( dest.enlarge( { 5, 0 } ) != &dest || dest.xMax() != 5 || dest.merge( src, src ) != &dest || !( src == dest ) ) result = false;
  for( int i=0; i<N; i++ ){
    vec_gen_rand( p );
    d = src.closest( p, &cp );
    if( d != src.closest( &p, &cp ) || !zIsTol( zVec2DDist( &p, &cp ) - d, 1e-9 ) || src.distanceFromPoint( p ) != src.distanceFromPoint( &p ) ||
        src.signedDistanceFromPoint( p ) != src.signedDistanceFromPoint( &p ) || src.pointIsInside( p, 1 ) != src.pointIsInside( &p, 1 ) ) result = false;
  }
  zAssert( C++::zAABox2D, result );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_line2d();
  assert_edge2d();
  assert_tri2d();
  assert_disk2d();
  assert_ellips2d();
  assert_aabox2d();
  return 0;
}
