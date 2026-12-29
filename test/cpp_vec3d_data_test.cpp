#include <zeo/zeo.h>

bool vec_data_test(zVec3DData *data)
{
  const zVec3D point{ 0, 1, 1 };
  const zVec3D nn_answer{ 1, 1, 1 };
  const zVec3D sp_answer{ 4, 4, 4 };
  zVec3D *nn;

  data->nearestNeighbor( &point, &nn );
  return *nn == nn_answer && *data->supportMap( ZVEC3DZ ) == sp_answer;
}

#define N 5

void assert_vec3ddata_empty(void)
{
  zVec3DData data{ 0 };
  zAssert( C++::zVec3DData (empty set), data.isEmpty() && !data.supportMap( ZVEC3DZ ) );
}

void assert_vec3ddata_array(void)
{
  zVec3DData data{ N };
  zVec3D v;
  for(int i=0; i<N; i++ )
    data.add( &v.create( i, i, i ) );
  zAssert( C++::zVec3DData (array), vec_data_test( &data ) );
}

void assert_vec3ddata_array_direct(void)
{
  zVec3D v[N];
  for(int i=0; i<N; i++ )
    v[i].create( i, i, i );
  zVec3DData data{ v, N };
  zAssert( C++::zVec3DData (direct array), vec_data_test( &data ) );
}

void assert_vec3ddata_list(void)
{
  zVec3DData data;
  data.initList();
  zVec3D v;
  for(int i=0; i<N; i++ )
    data.add( &v.create( i, i, i ) );
  zAssert( C++::zVec3DData (list), vec_data_test( &data ) );
}

void assert_vec3ddata_addrlist(void)
{
  zVec3DData data;
  zVec3DArray array;

  array.alloc( N );
  data.initAddrList();
  for(int i=0; i<N; i++ )
    data.add( &array.get(i)->create( i, i, i ) );
  zAssert( C++::zVec3DData (address list), vec_data_test( &data ) );
}

void assert_vec3ddata_array_ptr(void)
{
  zVec3DData data;
  zVec3DArray array;

  zAssert( C++::zVec3DData.assignArray (null pointer), !data.assignArray( NULL ) );
  array.alloc( N );
  for(int i=0; i<N; i++ )
    array.get(i)->create( i, i, i );
  data.assignArray( &array );
  zAssert( C++::zVec3DData (array pointer), vec_data_test( &data ) );
}

void assert_vec3ddata_list_ptr(void)
{
  zVec3DData data;
  zVec3DList list;
  zVec3D v;

  zAssert( C++::zVec3DData.assignList (null pointer), !data.assignList( NULL ) );
  zListInit( &list );
  for(int i=0; i<N; i++ )
    zVec3DListAdd( &list, &v.create( i, i, i ) );
  data.assignList( &list );
  zAssert( zVec3DData (list pointer), vec_data_test( &data ) );
  zVec3DListDestroy( &list );
}

void assert_vec3ddata_addrlist_ptr(void)
{
  zVec3DData data;
  zVec3DArray array;
  zVec3DAddrList list;

  zAssert( C++::zVec3DData.assignAddrList (null pointer), !data.assignAddrList( NULL ) );
  zListInit( &list );
  array.alloc( N );
  for(int i=0; i<N; i++ )
    zVec3DAddrListAdd( &list, &array.get(i)->create( i, i, i ) );
  data.assignAddrList( &list );
  zAssert( zVec3DData (address list pointer), vec_data_test( &data ) );
  zVec3DAddrListDestroy( &list );
}

void assert_vec3ddata_to_addrlist(void)
{
  zVec3DData data{ N };
  zVec3D v;
  zVec3DAddrList list;
  zVec3DAddrListCell *cp;
  bool result;

  zListInit( &list );
  for(int i=0; i<N; i++ )
    data.add( &v.create( i, i, i ) );
  result = data.toAddrList( &list ) && zListSize(&list) == N;
  zListForEach( &list, cp )
    if( data.find( cp->data ) != cp->data ) result = false;
  if( data.size() != N ) result = false; /* the original set must be kept */
  zVec3DAddrListDestroy( &list );
  zAssert( C++::zVec3DData.toAddrList, result );
}

#define M 100

void data_gen_rand(zVec3DData &data, int n)
{
  data.initArray( n );
  for( int i=0; i<n; i++ )
    data.add( { zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) } );
}

bool vec_is_near(const zVec3D &v1, const zVec3D &v2, double tol)
{
  return zVec3DDist( &v1, &v2 ) < tol;
}

bool data_match(zVec3DData &data1, zVec3DData &data2)
{
  zVec3D *v1, *v2;

  if( data1.size() != data2.size() ) return false;
  data1.rewind();
  data2.rewind();
  while( ( v1 = data1.fetch() ) && ( v2 = data2.fetch() ) )
    if( !zVec3DMatch( v1, v2 ) ) return false;
  return true;
}

void assert_vec3ddata_move(void)
{
  zVec3DData src;
  bool result = true;

  for( int i=0; i<3; i++ ){
    switch( i ){
    case 0: src.initArray( 3 ); break;
    case 1: src.initList(); break;
    default: src.initAddrList();
    }
    zVec3D v[] = { { 1, 0, 0 }, { 0, 2, 0 }, { 0, 0, 3 } };
    for( const zVec3D &p : v ) src.add( p );
    src.rewind();
    src.fetch();
    zVec3D *next = src.peek();
    zVec3DData dest{ std::move( src ) };
    if( dest.size() != 3 || dest.peek() != next || !src.isEmpty() || src.size() != 0 || src.fetch() ) result = false;
  }
  zAssert( C++::zVec3DData (move), result && !std::is_copy_constructible<zVec3DData>::value && !std::is_copy_assignable<zVec3DData>::value );
}

void assert_vec3ddata_reinit(void)
{
  zVec3DData data{ 2 };
  zVec3DArray array;
  zVec3D v[] = { { 1, 0, 0 }, { 0, 2, 0 } };
  bool result = true;

  data.add( v[0] );
  if( data.initList() != &data || !data.isEmpty() || !data.add( v[0] ) || !data.add( v[1] ) || data.size() != 2 ) result = false;
  if( data.initAddrList() != &data || !data.add( v[1] ) || data.find( v[1] ) != &v[1] ) result = false;
  if( data.assignArrayDirect( v, 2 ) != &data || data.find( v[0] ) != &v[0] ) result = false;
  array.alloc( 3 );
  if( data.assignArray( &array ) != &data || data.size() != 3 ) result = false;
  if( data.initArray( 1 ) != &data || !data.add( v[0] ) || data.add( v[1] ) ) result = false;
  zAssert( C++::zVec3DData (reinitialization), result );
}

void assert_vec3ddata_search(void)
{
  zVec3DData data, vicinity, vicinity_c, dest;
  zVec3DAddrList addrlist;
  zVec3D *nn, *nn_c;
  zFrame3D frame;
  bool result_nn = true, result_vicinity = true;

  data_gen_rand( data, M );
  for( int i=0; i<10; i++ ){
    zVec3D p{ zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) };
    double d = zVec3DDataNN( &data, &p, &nn_c );
    if( data.nearestNeighbor( p, &nn ) != d || nn != nn_c || data.nearestNeighbor( p ) != nn || data.nearestNeighbor( &p ) != nn ) result_nn = false;
    vicinity_c.destroy();
    zVec3DDataVicinity( &data, &p, 5, &vicinity_c );
    if( data.vicinity( p, 5, &vicinity ) != &vicinity || !data_match( vicinity, vicinity_c ) ) result_vicinity = false;
  }
  zAssert( C++::zVec3DData::nearestNeighbor, result_nn );
  zAssert( C++::zVec3DData::vicinity, result_vicinity );
  zVec3D dir{ 1, 2, 3 };
  zAssert( C++::zVec3DData::supportMap, data.supportMap( dir ) == zVec3DDataSupportMap( &data, &dir ) );
  zFrame3DIdent( &frame );
  frame.pos.create( 1, 2, 3 );
  bool result = true;
  for( int i=0; i<2; i++ ){ /* outputs are reused */
    if( !data.toAddrList( &addrlist ) || zListSize(&addrlist) != M ) result = false;
    if( !data.xform( frame, 2, &dest ) || dest.size() != M ) result = false;
  }
  zVec3DAddrListDestroy( &addrlist );
  zVec3D diff = dest.barycenter() - ( data.barycenter() + frame.pos ) * 2;
  zAssert( C++::zVec3DData::toAddrList + xform, result && zVec3DIsTiny( &diff ) );
}

void assert_vec3ddata_tree(void)
{
  zVec3DData data;
  zVec3DTree tree;
  zVec3DOctree octree;
  bool result = true;

  data_gen_rand( data, M );
  for( int i=0; i<2; i++ ){ /* outputs are reused */
    if( data.toTree( &tree ) != &tree || tree.size != M ) result = false;
    if( data.toOctree( &octree, -10, -10, -10, 10, 10, 10, 1 ) != &octree ) result = false;
  }
  for( int i=0; i<10; i++ ){
    zVec3D p{ zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) };
    const zVec3D *nn = data.nearestNeighbor( p );
    if( !zVec3DMatch( tree.nearestNeighbor( p ), nn ) || !zVec3DMatch( octree.nearestNeighbor( p ), nn ) ) result = false;
  }
  zAssert( C++::zVec3DData::toTree + toOctree, result );
}

void assert_vec3ddata_stat(void)
{
  zVec3DData data, data_empty;
  zVec3D c, c_ref, n, n_ref, evec[3], evec_ref[3];
  zMat3D cov, cov_ref;
  zPlane3D plane, plane_ref;
  zFrame3D frame, frame_ref;
  zAABox3D bb;
  double eval[3], eval_ref[3];
  bool result;

  data_gen_rand( data, M );
  zVec3DDataBarycenter( &data, &c_ref );
  zAssert( C++::zVec3DData::barycenter, data.barycenter( &c ) == &c && zVec3DMatch( &c, &c_ref ) && data.barycenter() == c_ref );
  zVec3DDataCov( &data, &c_ref, &cov_ref );
  result = data.cov( c, &cov ) && zMat3DMatch( &cov, &cov_ref ) && data.cov( &c, &cov ) && zMat3DMatch( &cov, &cov_ref );
  zVec3DDataBaryCov( &data, &c_ref, &cov_ref );
  zAssert( C++::zVec3DData::cov + baryCov, result && data.baryCov( &c, &cov ) && zVec3DMatch( &c, &c_ref ) && zMat3DMatch( &cov, &cov_ref ) );
  zVec3DDataPCA( &data, &c_ref, eval_ref, evec_ref );
  result = data.pca( c, eval, evec );
  for( int i=0; i<3; i++ )
    if( eval[i] != eval_ref[i] || !zVec3DMatch( &evec[i], &evec_ref[i] ) ) result = false;
  zVec3DDataBaryPCA( &data, &c_ref, eval_ref, evec_ref );
  if( !data.baryPCA( &c, eval, evec ) ) result = false;
  for( int i=0; i<3; i++ )
    if( eval[i] != eval_ref[i] || !zVec3DMatch( &evec[i], &evec_ref[i] ) ) result = false;
  zVec3DDataPCAFrame( &data, &frame_ref );
  zAssert( C++::zVec3DData::pca + baryPCA + pcaFrame, result && data.pcaFrame( &frame ) == &frame &&
    zVec3DMatch( &frame.pos, &frame_ref.pos ) && zMat3DMatch( &frame.att, &frame_ref.att ) );
  zVec3DDataMeanNormal( &data, &c_ref, &n_ref );
  zVec3DDataMeanPlane( &data, &c_ref, &plane_ref );
  zAssert( C++::zVec3DData::meanNormal + meanPlane, data.meanNormal( c, &n ) == &n && zVec3DMatch( &n, &n_ref ) &&
    data.meanPlane( &c, &plane ) == &plane && zVec3DMatch( zPlane3DOrg(&plane), zPlane3DOrg(&plane_ref) ) &&
    zVec3DMatch( zPlane3DNorm(&plane), zPlane3DNorm(&plane_ref) ) );
  zEchoOff();
  result = !data_empty.barycenter( &c ) && !data_empty.cov( c, &cov ) && !zeo::bv3d::aabb( &data_empty, &bb ) &&
    zVec3DIsTiny( &( c = data_empty.barycenter() ) );
  zEchoOn();
  zAssert( C++::zVec3DData (statistics of an empty set), result );
}

void assert_vec3ddata_bv(void)
{
  zVec3DData data;
  zVec3D *vp[6], *v;
  zAABox3D bb, bb_ref;
  zBox3D obb;
  zSphere3D ball;
  zEllips3D ellips;
  zPH3D ch, chs;
  zFrame3D frame;
  bool result = true;

  data_gen_rand( data, M );
  zVec3DDataAABB( &data, &bb_ref, NULL );
  if( zeo::bv3d::aabb( &data, &bb ) != &bb || !zVec3DMatch( &bb.min, &bb_ref.min ) || !zVec3DMatch( &bb.max, &bb_ref.max ) ||
      zeo::bv3d::aabb( &data, &bb, vp ) != &bb || vp[0]->c.x != bb.max.c.x ) result = false;
  bb = zeo::bv3d::aabb( &data );
  if( !zVec3DMatch( &bb.min, &bb_ref.min ) || !zVec3DMatch( &bb.max, &bb_ref.max ) ) result = false;
  zMat3DFromZYX( &frame.att, 0.1, 0.2, 0.3 );
  zVec3DDataAABBXform( &data, &bb_ref, &frame );
  if( zeo::bv3d::aabb( &data, &bb, &frame ) != &bb || !zVec3DMatch( &bb.min, &bb_ref.min ) || !zVec3DMatch( &bb.max, &bb_ref.max ) ) result = false;
  zAssert( C++::zeo::bv3d::aabb, result );
  result = zeo::bv3d::obb( &data, &obb ) == &obb && zeo::bv3d::boundingBall( &data, &ball ) > 0 && zeo::bv3d::boundingBall( &data, &ball, vp ) > 0 &&
    zeo::bv3d::boundingEllips( &data, &ellips ) == &ellips;
  for( int i=0; i<2; i++ ) /* outputs are reused */
    if( zeo::bv3d::convexHull( &data, &ch ) != &ch || zeo::bv3d::convexHull( &data, &chs, 0.5 ) != &chs ) result = false;
  data.rewind();
  while( ( v = data.fetch() ) )
    if( !zBox3DPointIsInside( &obb, v, 1e-9 ) || !zSphere3DPointIsInside( &ball, v, 1e-9 ) || !zEllips3DPointIsInside( &ellips, v, 1e-9 ) ||
        !zPH3DPointIsInside( &ch, v, 1e-9 ) || !zPH3DPointIsInside( &chs, v, 0.5 + 1e-9 ) ) result = false;
  zAssert( C++::zeo::bv3d::obb + boundingBall + boundingEllips + convexHull, result );
}

void assert_vec3ddata_registration(void)
{
  zVec3DData data, dest, normal;
  zFrame3D frame, result_frame;
  zMat3D err;
  bool result = true;

  data_gen_rand( data, M );
  frame.pos.create( 0.1, -0.2, 0.1 );
  zMat3DFromZYX( &frame.att, 0.02, -0.01, 0.03 );
  data.xform( frame, 1, &dest );
  if( zeo::identFrame( &data, &dest, &result_frame ) != &result_frame ||
      !vec_is_near( result_frame.pos, frame.pos, 1e-9 ) || !zMat3DIsTol( zMat3DSub( &result_frame.att, &frame.att, &err ), 1e-9 ) ) result = false;
  result_frame = frame;
  if( zeo::icp( &data, &dest, &result_frame, 1, 1e-6 ) != &result_frame ||
      !vec_is_near( result_frame.pos, frame.pos, 1e-6 ) ) result = false;
  zAssert( C++::zeo::identFrame + icp, result );
  result = true;
  zEchoOff(); /* points near the corners have few neighbors */
  for( int i=0; i<2; i++ ) /* outputs are reused */
    if( zeo::normalVec( &data, 10, &normal ) != &normal || normal.size() != M ) result = false;
  zEchoOn();
  zAssert( C++::zeo::normalVec, result );
}

#define PCD_TEST_FILE "cpp_vec3d_data_test.pcd"

void assert_vec3ddata_pcd(void)
{
  zVec3DData data, data_read;
  const char *format[] = { "ascii", "binary" };
  zVec3D *v1, *v2;
  FILE *fp;
  bool result = true;

  data_gen_rand( data, M );
  for( int i=0; i<4; i++ ){ /* data_read is reused */
    if( i < 2 ){
      if( !data.writePCD( PCD_TEST_FILE, format[i%2] ) || !data_read.readPCD( PCD_TEST_FILE ) ) result = false;
    } else{
      if( ( fp = fopen( PCD_TEST_FILE, "wb" ) ) ){
        if( !data.fwritePCD( fp, format[i%2] ) ) result = false;
        fclose( fp );
      }
      if( ( fp = fopen( PCD_TEST_FILE, "rb" ) ) ){
        if( !data_read.freadPCD( fp ) ) result = false;
        fclose( fp );
      }
    }
    if( data_read.size() != M ) result = false;
    data.rewind();
    data_read.rewind();
    while( ( v1 = data.fetch() ) && ( v2 = data_read.fetch() ) )
      if( !vec_is_near( *v1, *v2, 1e-4 ) ) result = false;
  }
  remove( PCD_TEST_FILE );
  zEchoOff();
  if( data_read.readPCD( PCD_TEST_FILE ) || !data_read.isEmpty() ) result = false; /* missing file */
  zEchoOn();
  zAssert( C++::zVec3DData (read/write of PCD files), result );
}

void assert_vec3ddata_delaunay(void)
{
  zVec3DData data;
  zDelaunayTetra3DList tl;
  zDelaunayTetra3DListCell *tc;
  zPH3D ch;
  double vol;
  bool result = true;

  data_gen_rand( data, N );
  zeo::bv3d::convexHull( &data, &ch );
  for( int i=0; i<2; i++ ){ /* the output is reused */
    if( !zeo::delaunayTetrahedralize( &data, &tl ) || zListIsEmpty( &tl ) ) result = false;
    vol = 0;
    zListForEach( &tl, tc ) vol += tc->data.t.signedVolume();
    if( !zIsTol( vol - ch.volume(), 1e-9 * ch.volume() ) ) result = false;
  }
  zDelaunayTetra3DList tl2( std::move( tl ) );
  if( !tl.isEmpty() || tl2.isEmpty() || tl2.moveto( tl ) != &tl || tl.isEmpty() ) result = false;
  zAssert( C++::zeo::delaunayTetrahedralize, result );
}

void assert_vec3ddata_voronoi(void)
{
  zVec3DData data;
  zVoronoi3DList vl;
  zVoronoi3DCell *vc;
  bool result = true;

  data_gen_rand( data, N );
  for( int i=0; i<2; i++ ){ /* the output is reused */
    if( !zeo::voronoiDiagram( &data, &vl ) || zListSize( &vl ) != zVec3DDataSize( &data ) ) result = false;
    zListForEach( &vl, vc )
      if( !vc->data.cell.isConvex() || !vc->data.cell.pointIsInside( vc->data.seed ) ) result = false;
  }
  zVoronoi3DList vl2( std::move( vl ) );
  if( !vl.isEmpty() || vl2.isEmpty() || vl2.moveto( vl ) != &vl || vl.isEmpty() ) result = false;
  zAssert( C++::zeo::voronoiDiagram (3D), result );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_vec3ddata_empty();
  assert_vec3ddata_array();
  assert_vec3ddata_array_direct();
  assert_vec3ddata_list();
  assert_vec3ddata_addrlist();
  assert_vec3ddata_array_ptr();
  assert_vec3ddata_list_ptr();
  assert_vec3ddata_addrlist_ptr();
  assert_vec3ddata_to_addrlist();
  assert_vec3ddata_move();
  assert_vec3ddata_reinit();
  assert_vec3ddata_search();
  assert_vec3ddata_tree();
  assert_vec3ddata_stat();
  assert_vec3ddata_bv();
  assert_vec3ddata_delaunay();
  assert_vec3ddata_voronoi();
  assert_vec3ddata_registration();
  assert_vec3ddata_pcd();
  return 0;
}
