#include <zeo/zeo_vec3d_data.h>
#include <zeo/zeo_vec3d_profile.h>

bool vec_data_test(zVec3DData *data)
{
#ifdef __cplusplus
  zVec3D point{ 0, 1, 1 };
  zVec3D nn_answer{ 1, 1, 1 };
  zVec3D sp_answer{ 4, 4, 4 };
#else
  zVec3D point     = { { 0, 1, 1 } };
  zVec3D nn_answer = { { 1, 1, 1 } };
  zVec3D sp_answer = { { 4, 4, 4 } };
#endif
  zVec3D *nn;

  zVec3DDataNN( data, &point, &nn );
  return zVec3DEqual( nn, &nn_answer ) && zVec3DEqual( zVec3DDataSupportMap( data, ZVEC3DZ ), &sp_answer );
}

#define N 5

void assert_vec3ddata_empty(void)
{
  zVec3DData data;
  bool result;

  zVec3DDataInitArray( &data, 0 );
  result = zVec3DDataIsEmpty( &data ) && !zVec3DDataSupportMap( &data, ZVEC3DZ );
  zVec3DDataDestroy( &data );
  zAssert( zVec3DData (empty set), result );
}

void assert_vec3ddata_array(void)
{
  zVec3DData data;
  zVec3D v;
  int i;
  bool result;

  zVec3DDataInitArray( &data, N );
  for( i=0; i<N; i++ )
    zVec3DDataAdd( &data, zVec3DCreate( &v, i, i, i ) );
  result = vec_data_test( &data );
  zVec3DDataDestroy( &data );
  zAssert( zVec3DData (array), result );
}

void assert_vec3ddata_array_direct(void)
{
  zVec3DData data;
  zVec3D v[N];
  int i;
  bool result;

  for( i=0; i<N; i++ )
    zVec3DCreate( &v[i], i, i, i );
  zVec3DDataAssignArrayDirect( &data, v, N );
  result = vec_data_test( &data );
  zVec3DDataDestroy( &data );
  zAssert( zVec3DData (direct array), result );
}

void assert_vec3ddata_list(void)
{
  zVec3DData data;
  zVec3D v;
  int i;
  bool result;

  zVec3DDataInitList( &data );
  for( i=0; i<N; i++ )
    zVec3DDataAdd( &data, zVec3DCreate( &v, i, i, i ) );
  result = vec_data_test( &data );
  zVec3DDataDestroy( &data );
  zAssert( zVec3DData (list), result );
}

void assert_vec3ddata_addrlist(void)
{
  zVec3DData data;
  zVec3DArray array;
  int i;
  bool result;

  zVec3DArrayAlloc( &array, N );
  zVec3DDataInitAddrList( &data );
  for( i=0; i<N; i++ ){
    zVec3DDataAdd( &data, zVec3DCreate( zArrayElemNC(&array,i), i, i, i ) );
  }
  result = vec_data_test( &data );
  zVec3DDataDestroy( &data );
  zVec3DArrayFree( &array );
  zAssert( zVec3DData (address list), result );
}

/* check if a set has n vectors ( k, ... ), k = 0..n-1, and if they are visited in the order of addition
 * for an array or in any order for a list. */
static bool _check_vec3ddata_visit(zVec3DData *data, int n, bool ordered)
{
  zVec3D *v, *vp;
  int i, k, count[N+1];

  if( zVec3DDataSize( data ) != n ) return false;
  for( i=0; i<=N; i++ ) count[i] = 0;
  zVec3DDataRewind( data );
  for( i=0; i<n; i++ ){
    vp = zVec3DDataPeek( data );
    if( zVec3DDataPeek( data ) != vp ) return false; /* the cursor must not be moved */
    if( !( v = zVec3DDataFetch( data ) ) || v != vp ) return false;
    k = (int)v->c.x;
    if( k < 0 || k >= n || ( ordered && k != i ) ) return false;
    count[k]++;
  }
  for( i=0; i<n; i++ )
    if( count[i] != 1 ) return false;
  return !zVec3DDataPeek( data ) && !zVec3DDataFetch( data );
}

/* add vectors after the cursor is moved by Rewind and Fetch. */
static bool _check_vec3ddata_add(zVec3DData *data, bool ordered)
{
  zVec3D v[N];
  int i;
  bool result = true;

  for( i=0; i<N; i++ ){
    if( !zVec3DDataAdd( data, zVec3DCreate( &v[i], i, i, i ) ) ) result = false;
    if( !_check_vec3ddata_visit( data, i+1, ordered ) ) result = false;
    zVec3DDataRewind( data );
    if( i % 2 == 1 ) zVec3DDataFetch( data );
  }
  if( ordered ){ /* an array must refuse a vector beyond the capacity without breaking the others */
    if( zVec3DDataAdd( data, &v[0] ) || !_check_vec3ddata_visit( data, N, ordered ) ) result = false;
  }
  zVec3DDataDestroy( data );
  return result;
}

void assert_vec3ddata_add_visit(void)
{
  zVec3DData data;

  zVec3DDataInitArray( &data, N );
  zAssert( zVec3DDataAdd / Rewind / Peek / Fetch (array), _check_vec3ddata_add( &data, true ) );
  zVec3DDataInitList( &data );
  zAssert( zVec3DDataAdd / Rewind / Peek / Fetch (list), _check_vec3ddata_add( &data, false ) );
  zVec3DDataInitAddrList( &data );
  zAssert( zVec3DDataAdd / Rewind / Peek / Fetch (address list), _check_vec3ddata_add( &data, false ) );
}

void assert_vec3ddata_array_ptr(void)
{
  zVec3DData data;
  zVec3DArray array;
  int i;
  bool result;

  zAssert( zVec3DDataAssignArray (null pointer), !zVec3DDataAssignArray( &data, NULL ) );
  zVec3DArrayAlloc( &array, N );
  for( i=0; i<N; i++ )
    zVec3DCreate( zArrayElemNC(&array,i), i, i, i );
  zVec3DDataAssignArray( &data, &array );
  result = vec_data_test( &data );
  zVec3DDataDestroy( &data );
  zVec3DArrayFree( &array );
  zAssert( zVec3DData (array pointer), result );
}

void assert_vec3ddata_list_ptr(void)
{
  zVec3DData data;
  zVec3DList list;
  zVec3D v;
  int i;
  bool result;

  zAssert( zVec3DDataAssignList (null pointer), !zVec3DDataAssignList( &data, NULL ) );
  zListInit( &list );
  for( i=0; i<N; i++ )
    zVec3DListAdd( &list, zVec3DCreate( &v, i, i, i ) );
  zVec3DDataAssignList( &data, &list );
  result = vec_data_test( &data );
  zVec3DDataDestroy( &data );
  zVec3DListDestroy( &list );
  zAssert( zVec3DData (list pointer), result );
}

void assert_vec3ddata_addrlist_ptr(void)
{
  zVec3DData data;
  zVec3DArray array;
  zVec3DAddrList list;
  int i;
  bool result;

  zAssert( zVec3DDataAssignAddrList (null pointer), !zVec3DDataAssignAddrList( &data, NULL ) );
  zListInit( &list );
  zVec3DArrayAlloc( &array, N );
  for( i=0; i<N; i++ )
    zVec3DAddrListAdd( &list, zVec3DCreate( zArrayElemNC(&array,i), i, i, i ) );
  zVec3DDataAssignAddrList( &data, &list );
  result = vec_data_test( &data );
  zVec3DDataDestroy( &data );
  zVec3DAddrListDestroy( &list );
  zVec3DArrayFree( &array );
  zAssert( zVec3DData (address list pointer), result );
}

#define NP 1000

int cmp(void *a, void *b, void *dummy)
{
  zVec3D *v1, *v2;

  v1 = &((zVec3DListCell*)a)->data;
  v2 = &((zVec3DListCell*)b)->data;
  if( v1->e[zX] > v2->e[zX] ) return 1;
  if( v1->e[zX] < v2->e[zX] ) return -1;
  if( v1->e[zY] > v2->e[zY] ) return 1;
  if( v1->e[zY] < v2->e[zY] ) return -1;
  if( v1->e[zZ] > v2->e[zZ] ) return 1;
  if( v1->e[zZ] < v2->e[zZ] ) return -1;
  return 0;
}

void assert_vicinity(void)
{
  zVec3DTree tree;
  zVec3DOctree octree;
  zVec3DData vicinity_tree, vicinity_octree;
  zVec3D point, *v;
  bool result = true;
  int i;

  zVec3DTreeInit( &tree );
  zAABox3DCreate( &tree.data.region, -10, -10, -10, 10, 10, 10 );
  zVec3DOctreeInit( &octree, -10, -10, -10, 10, 10, 10, 1 );
  for( i=0; i<NP; i++ ){
    zVec3DCreate( &point, zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
    zVec3DTreeAddPoint( &tree, &point );
    zVec3DOctreeAddPoint( &octree, &point );
  }

  zVec3DCreate( &point, zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );

  zVec3DTreeVicinity( &tree, &point, 5, &vicinity_tree );

  zVec3DOctreeVicinity( &octree, &point, 5, &vicinity_octree );

  if( zVec3DDataSize(&vicinity_tree) != zVec3DDataSize(&vicinity_octree) ){
    eprintf( "size of vicinity (by kd-tree) = %d\n", zVec3DDataSize(&vicinity_tree) );
    eprintf( "size of vicinity (by kd-tree) = %d\n", zVec3DDataSize(&vicinity_octree) );
    result = false;
  }
  /* brute-force confirmation */
  zVec3DDataRewind( &vicinity_tree );
  while( ( v = zVec3DDataFetch( &vicinity_tree ) ) )
    if( !zVec3DDataFind( &vicinity_octree, v ) ){
      eprintf( "point not found in the octree: " );
      zVec3DFPrint( stderr, v );
      result = false;
    }
  zVec3DDataRewind( &vicinity_octree );
  while( ( v = zVec3DDataFetch( &vicinity_octree ) ) )
    if( !zVec3DDataFind( &vicinity_tree, v ) ){
      eprintf( "point not found in the kd-tree: " );
      zVec3DFPrint( stderr, v );
      result = false;
    }

  zVec3DDataDestroy( &vicinity_tree );
  zVec3DDataDestroy( &vicinity_octree );
  zVec3DTreeDestroy( &tree );
  zVec3DOctreeDestroy( &octree );
  zAssert( zVec3DTreeVicinity + zVec3DOctreeVicinity, result );
}

void generate_frame(zFrame3D *frame)
{
  zVec3DCreate( zFrame3DPos(frame), zRandF(-5,5), zRandF(-5,5), zRandF(-5,5) );
  zMat3DFromZYX( zFrame3DAtt(frame), zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
}

void generate_points(zVec3DData *src, zVec3DData *dest, zFrame3D *frame, int n, double tol)
{
  zVec3D po, p, noise;

  while( --n >= 0 ){
    zVec3DCreate( &po, zRandF(-5,5), zRandF(-5,5), zRandF(-5,5) );
    zVec3DCreate( &noise, zRandF(-tol,tol), zRandF(-tol,tol), zRandF(-tol,tol) );
    zXform3D( frame, &po, &p );
    zVec3DAddDRC( &p, &noise );
    zVec3DDataAdd( src, &po );
    zVec3DDataAdd( dest, &p );
  }
}

bool check_frame_error(zFrame3D *frame, zFrame3D *frame_ident, double tol)
{
  zVec6D error;

  zFrame3DError( frame, frame_ident, &error );
  return zVec6DIsTol( &error, tol );
}

void assert_frame_ident(void)
{
  int testnum = 1000;
  double tol = 1.0e-4;
  zVec3DData src, dest;
  zFrame3D frame, frame_ident;
  bool result;

  zVec3DDataInitList( &src );
  zVec3DDataInitList( &dest );
  generate_frame( &frame );
  generate_points( &src, &dest, &frame, testnum, tol );
  zVec3DDataIdentFrame( &src, &dest, &frame_ident );
  result = check_frame_error( &frame, &frame_ident, tol );
  zVec3DDataDestroy( &dest );
  zVec3DDataDestroy( &src );
  zAssert( zVec3DDataIdentFrame, result );
}

void assert_frame_ident_coplanar(void)
{
  int i, j, testnum = 100;
  zVec3DData src, dest;
  zFrame3D frame, frame_ident;
  zVec3D po, p;
  double z;
  bool result = true;

  for( i=0; i<testnum; i++ ){
    zVec3DDataInitList( &src );
    zVec3DDataInitList( &dest );
    generate_frame( &frame );
    z = zRandF(-5,5);
    for( j=0; j<10; j++ ){
      zVec3DCreate( &po, zRandF(-5,5), zRandF(-5,5), z );
      zXform3D( &frame, &po, &p );
      zVec3DDataAdd( &src, &po );
      zVec3DDataAdd( &dest, &p );
    }
    if( !zVec3DDataIdentFrame( &src, &dest, &frame_ident ) ||
        zMat3DDet( zFrame3DAtt(&frame_ident) ) < 0 ||
        !check_frame_error( &frame, &frame_ident, zTOL ) ) result = false;
    zVec3DDataDestroy( &dest );
    zVec3DDataDestroy( &src );
  }
  zAssert( zVec3DDataIdentFrame (coplanar points), result );
}

void assert_frame_ident_barycenter(void)
{
  int i, j, testnum = 100;
  zVec3DData src, dest;
  zFrame3D frame, frame_ident;
  zVec3D po, p, offset, gs, gd;
  bool result = true;

  for( i=0; i<testnum; i++ ){
    zVec3DDataInitList( &src );
    zVec3DDataInitList( &dest );
    generate_frame( &frame );
    zVec3DCreate( &offset, zRandF(-100,100), zRandF(-100,100), zRandF(-100,100) );
    for( j=0; j<20; j++ ){
      zVec3DCreate( &po, zRandF(-1,1), zRandF(-1,1), zRandF(-1,1) );
      zVec3DAddDRC( &po, &offset );
      zXform3D( &frame, &po, &p );
      p.c.x += zRandF(-0.1,0.1);
      p.c.y += zRandF(-0.1,0.1);
      p.c.z += zRandF(-0.1,0.1);
      zVec3DDataAdd( &src, &po );
      zVec3DDataAdd( &dest, &p );
    }
    zVec3DDataBarycenter( &src, &gs );
    zVec3DDataBarycenter( &dest, &gd );
    if( !zVec3DDataIdentFrame( &src, &dest, &frame_ident ) ) result = false;
    zXform3D( &frame_ident, &gs, &p );
    if( !zVec3DIsTol( zVec3DSubDRC( &p, &gd ), zTOL * ( 1 + zVec3DNorm( &gd ) ) ) ) result = false;
    zVec3DDataDestroy( &dest );
    zVec3DDataDestroy( &src );
  }
  zAssert( zVec3DDataIdentFrame (barycenters of noisy points), result );
}

void assert_frame_ident_collinear(void)
{
  int j;
  zVec3DData src, dest;
  zFrame3D frame, frame_ident;
  zVec3D po, p, dir;
  double t;
  bool result;

  zVec3DDataInitList( &src );
  zVec3DDataInitList( &dest );
  generate_frame( &frame );
  zVec3DCreate( &dir, zRandF(-1,1), zRandF(-1,1), zRandF(-1,1) );
  for( j=0; j<10; j++ ){
    t = zRandF(-5,5);
    zVec3DMul( &dir, t, &po );
    zXform3D( &frame, &po, &p );
    zVec3DDataAdd( &src, &po );
    zVec3DDataAdd( &dest, &p );
  }
  result = zVec3DDataIdentFrame( &src, &dest, &frame_ident ) == NULL;
  zAssert( zVec3DDataIdentFrame (collinear points), result );
  result = zVec3DDataICP( &src, &dest, &frame_ident, 1.0, 1.0e-10 ) == NULL;
  zAssert( zVec3DDataICP (collinear points), result );
  zVec3DDataDestroy( &dest );
  zVec3DDataDestroy( &src );
}

void assert_icp_offset(void)
{
  int i, k, testnum = 10;
  zVec3DData src, dest;
  zFrame3D frame, frame_icp;
  zVec3D po, p;
  bool result = true;

  for( k=0; k<testnum; k++ ){
    zVec3DCreate( zFrame3DPos(&frame), zRandF(-0.2,0.2), zRandF(-0.2,0.2), zRandF(-0.2,0.2) );
    zMat3DFromZYX( zFrame3DAtt(&frame), 0.2*zPI*zRandF(-1,1), 0.2*zPI*zRandF(-1,1), 0.2*zPI*zRandF(-1,1) );
    zVec3DDataInitList( &src );
    zVec3DDataInitList( &dest );
    for( i=0; i<1000; i++ ){ /* points apart from the origin */
      zVec3DCreate( &po, zRandF(-1,1)+5, zRandF(-0.5,0.5)+5, zRandF(-0.2,0.2)+5 );
      zXform3D( &frame, &po, &p );
      zVec3DDataAdd( &src, &po );
      zVec3DDataAdd( &dest, &p );
    }
    if( !zVec3DDataICP( &src, &dest, &frame_icp, 0.1, 1.0e-6 ) ||
        !check_frame_error( &frame, &frame_icp, 1.0e-4 ) ) result = false;
    zVec3DDataDestroy( &dest );
    zVec3DDataDestroy( &src );
  }
  zAssert( zVec3DDataICP (points apart from the origin), result );
}

void assert_normal_vec(void)
{
  zVec3DData data, normal_tree, normal_octree;
  zVec3D v, *n;
  int i, j;
  bool result;

  zVec3DDataInitArray( &data, 100 );
  for( i=0; i<10; i++ )
    for( j=0; j<10; j++ )
      zVec3DDataAdd( &data, zVec3DCreate( &v, i, j, 0 ) );
  result = zVec3DDataNormalVec_Tree( &data, 2.5, &normal_tree ) && zVec3DDataNormalVec_Octree( &data, 2.5, &normal_octree ) &&
    zVec3DDataSize(&normal_tree) == zVec3DDataSize(&data) && zVec3DDataSize(&normal_octree) == zVec3DDataSize(&data);
  zVec3DDataRewind( &normal_tree );
  while( ( n = zVec3DDataFetch( &normal_tree ) ) )
    if( !zIsTiny( fabs(n->c.z) - 1 ) ) result = false;
  zVec3DDataRewind( &normal_octree );
  while( ( n = zVec3DDataFetch( &normal_octree ) ) )
    if( !zIsTiny( fabs(n->c.z) - 1 ) ) result = false;
  zVec3DDataDestroy( &normal_octree );
  zVec3DDataDestroy( &normal_tree );
  zVec3DDataDestroy( &data );
  zAssert( zVec3DDataNormalVec_Tree + zVec3DDataNormalVec_Octree, result );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_vec3ddata_empty();
  assert_vec3ddata_array();
  assert_vec3ddata_array_direct();
  assert_vec3ddata_list();
  assert_vec3ddata_addrlist();
  assert_vec3ddata_add_visit();
  assert_vec3ddata_array_ptr();
  assert_vec3ddata_list_ptr();
  assert_vec3ddata_addrlist_ptr();
  assert_vicinity();
  assert_frame_ident();
  assert_frame_ident_coplanar();
  assert_frame_ident_barycenter();
  assert_frame_ident_collinear();
  assert_icp_offset();
  assert_normal_vec();
  return 0;
}
