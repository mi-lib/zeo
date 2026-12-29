#include <zeo/zeo.h>

#define N 50

void data_gen_rand(zVec2DData &data, int n)
{
  data.initArray( n );
  for( int i=0; i<n; i++ )
    data.add( { zRandF(-10,10), zRandF(-10,10) } );
}

void assert_vec2ddata_construct(void)
{
  zVec2D v[] = { { 1, 0 }, { 0, 2 }, { 3, 3 } };
  zVec2DData data;
  bool result;

  result = data.isEmpty() && data.size() == 0 && !data.fetch();
  if( data.initList() != &data || !data.add( v[0] ) || !data.add( &v[1] ) || data.size() != 2 ) result = false;
  if( data.assignArrayDirect( v, 3 ) != &data || data.find( v[1] ) != &v[1] ) result = false;
  if( data.supportMap( zVec2D( 1, 1 ) ) != &v[2] ) result = false;
  zVec2DData dest{ std::move( data ) };
  if( dest.size() != 3 || !data.isEmpty() ) result = false;
  zAssert( C++::zVec2DData (construction, reinitialization and move), result &&
    !std::is_copy_constructible<zVec2DData>::value && !std::is_copy_assignable<zVec2DData>::value );
}

void assert_vec2ddata_search(void)
{
  zVec2DData data, vicinity, dest;
  zVec2DAddrList addrlist;
  zVec2D *nn, *nn_c, *v;
  zFrame2D frame;
  bool result = true;
  int count;

  zFrame2DIdent( &frame );
  data_gen_rand( data, N );
  for( int i=0; i<10; i++ ){
    zVec2D p{ zRandF(-10,10), zRandF(-10,10) };
    double d = zVec2DDataNN( &data, &p, &nn_c );
    if( data.nearestNeighbor( p, &nn ) != d || nn != nn_c || data.nearestNeighbor( p ) != nn ) result = false;
    count = 0;
    data.rewind();
    while( ( v = data.fetch() ) )
      if( zVec2DDist( v, &p ) < 5 ) count++;
    if( data.vicinity( p, 5, &vicinity ) != &vicinity || vicinity.size() != count ) result = false;
    /* outputs are reused */
    if( !data.toAddrList( &addrlist ) || zListSize(&addrlist) != N ) result = false;
    if( !data.xform( frame, 2, &dest ) || dest.size() != N ) result = false;
  }
  zVec2DAddrListDestroy( &addrlist );
  zAssert( C++::zVec2DData::nearestNeighbor + vicinity + toAddrList + xform, result );
}

void assert_vec2ddata_bv(void)
{
  zVec2DData data;
  zAABox2D bb, bb_ref;
  zDisk2D ball;
  zPG2D ch;
  zVec2D *vp[4], *v;
  bool result;

  data_gen_rand( data, N );
  zVec2DDataAABB( &data, &bb_ref, NULL );
  result = zeo::bv2d::aabb( &data, &bb, vp ) == &bb && zVec2DMatch( &bb.min, &bb_ref.min ) && zVec2DMatch( &bb.max, &bb_ref.max ) &&
    vp[0]->c.x == bb.max.c.x;
  bb = zeo::bv2d::aabb( &data );
  if( !zVec2DMatch( &bb.min, &bb_ref.min ) || !zVec2DMatch( &bb.max, &bb_ref.max ) ) result = false;
  if( zeo::bv2d::boundingBall( &data, &ball ) <= 0 ) result = false;
  for( int i=0; i<2; i++ ) /* the output is reused */
    if( zeo::bv2d::convexHull( &data, &ch ) != &ch ) result = false;
  data.rewind();
  while( ( v = data.fetch() ) )
    if( !zDisk2DPointIsInside( &ball, v, 1e-9 ) || !zPG2DPointIsInside( &ch, v, 1e-9 ) ) result = false;
  zAssert( C++::zeo::bv2d::aabb + boundingBall + convexHull, result );
}

void assert_vec2ddata_voronoi(void)
{
  zVec2DData data;
  zDelaunayTri2DList tl;
  zVoronoi2DList vl;
  zPG2D ch;
  bool result = true;

  data_gen_rand( data, N );
  zeo::bv2d::convexHull( &data, &ch );
  for( int i=0; i<2; i++ ){ /* outputs are reused */
    if( !zeo::delaunayTriangulate( &data, &tl ) || zListIsEmpty( &tl ) || zListSize(&tl) > 2*N-2-ch.numVert() ) result = false;
    if( !zeo::voronoiDiagram( &data, &vl ) || zListSize(&vl) != N ) result = false;
  }
  zDelaunayTri2DListDestroy( &tl );
  zVoronoi2DListDestroy( &vl );
  zAssert( C++::zeo::delaunayTriangulate + voronoiDiagram, result );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_vec2ddata_construct();
  assert_vec2ddata_search();
  assert_vec2ddata_bv();
  assert_vec2ddata_voronoi();
  return 0;
}
