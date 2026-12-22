#include <zeo/zeo_vec2d_data.h>

/* a constant vector, which is initialized by the constructor in C++. */
#ifdef __cplusplus
#define _vec2D_(x,y) { x, y }
#else
#define _vec2D_(x,y) { { x, y } }
#endif /* __cplusplus */

bool vec_data_test(zVec2DData *data)
{
  zVec2D point, *nn;
  zVec2D nn_answer = _vec2D_( 1, 1 );
  zVec2D sp_answer = _vec2D_( 4, 4 );

  zVec2DCreate( &point, 0.5, 1 );
  zVec2DDataNN( data, &point, &nn );
  return zVec2DEqual( nn, &nn_answer ) && zVec2DEqual( zVec2DDataSupportMap( data, ZVEC2DY ), &sp_answer );
}

#define N 5

void assert_vec2ddata_empty(void)
{
  zVec2DData data;
  bool result;

  zVec2DDataInitArray( &data, 0 );
  result = zVec2DDataIsEmpty( &data ) && !zVec2DDataSupportMap( &data, ZVEC2DY );
  zVec2DDataDestroy( &data );
  zAssert( zVec2DData (empty set), result );
}

void assert_vec2ddata_array(void)
{
  zVec2DData data;
  zVec2D v;
  int i;
  bool result;

  zVec2DDataInitArray( &data, N );
  for( i=0; i<N; i++ )
    zVec2DDataAdd( &data, zVec2DCreate( &v, i, i ) );
  result = vec_data_test( &data );
  zVec2DDataDestroy( &data );
  zAssert( zVec2DData (array), result );
}

void assert_vec2ddata_array_direct(void)
{
  zVec2DData data;
  zVec2D v[N];
  int i;
  bool result;

  for( i=0; i<N; i++ )
    zVec2DCreate( &v[i], i, i );
  zVec2DDataAssignArrayDirect( &data, v, N );
  result = vec_data_test( &data );
  zVec2DDataDestroy( &data );
  zAssert( zVec2DData (direct array), result );
}

void assert_vec2ddata_list(void)
{
  zVec2DData data;
  zVec2D v;
  int i;
  bool result;

  zVec2DDataInitList( &data );
  for( i=0; i<N; i++ )
    zVec2DDataAdd( &data, zVec2DCreate( &v, i, i ) );
  result = vec_data_test( &data );
  zVec2DDataDestroy( &data );
  zAssert( zVec2DData (list), result );
}

void assert_vec2ddata_addrlist(void)
{
  zVec2DData data;
  zVec2DArray array;
  int i;
  bool result;

  zVec2DArrayAlloc( &array, N );
  zVec2DDataInitAddrList( &data );
  for( i=0; i<N; i++ ){
    zVec2DDataAdd( &data, zVec2DCreate( zArrayElemNC(&array,i), i, i ) );
  }
  result = vec_data_test( &data );
  zVec2DDataDestroy( &data );
  zVec2DArrayFree( &array );
  zAssert( zVec2DData (address list), result );
}

/* check if a set has n vectors ( k, ... ), k = 0..n-1, and if they are visited in the order of addition
 * for an array or in any order for a list. */
static bool _check_vec2ddata_visit(zVec2DData *data, int n, bool ordered)
{
  zVec2D *v, *vp;
  int i, k, count[N+1];

  if( zVec2DDataSize( data ) != n ) return false;
  for( i=0; i<=N; i++ ) count[i] = 0;
  zVec2DDataRewind( data );
  for( i=0; i<n; i++ ){
    vp = zVec2DDataPeek( data );
    if( zVec2DDataPeek( data ) != vp ) return false; /* the cursor must not be moved */
    if( !( v = zVec2DDataFetch( data ) ) || v != vp ) return false;
    k = (int)v->c.x;
    if( k < 0 || k >= n || ( ordered && k != i ) ) return false;
    count[k]++;
  }
  for( i=0; i<n; i++ )
    if( count[i] != 1 ) return false;
  return !zVec2DDataPeek( data ) && !zVec2DDataFetch( data );
}

/* add vectors after the cursor is moved by Rewind and Fetch. */
static bool _check_vec2ddata_add(zVec2DData *data, bool ordered)
{
  zVec2D v[N];
  int i;
  bool result = true;

  for( i=0; i<N; i++ ){
    if( !zVec2DDataAdd( data, zVec2DCreate( &v[i], i, i ) ) ) result = false;
    if( !_check_vec2ddata_visit( data, i+1, ordered ) ) result = false;
    zVec2DDataRewind( data );
    if( i % 2 == 1 ) zVec2DDataFetch( data );
  }
  if( ordered ){ /* an array must refuse a vector beyond the capacity without breaking the others */
    if( zVec2DDataAdd( data, &v[0] ) || !_check_vec2ddata_visit( data, N, ordered ) ) result = false;
  }
  zVec2DDataDestroy( data );
  return result;
}

void assert_vec2ddata_add_visit(void)
{
  zVec2DData data;

  zVec2DDataInitArray( &data, N );
  zAssert( zVec2DDataAdd / Rewind / Peek / Fetch (array), _check_vec2ddata_add( &data, true ) );
  zVec2DDataInitList( &data );
  zAssert( zVec2DDataAdd / Rewind / Peek / Fetch (list), _check_vec2ddata_add( &data, false ) );
  zVec2DDataInitAddrList( &data );
  zAssert( zVec2DDataAdd / Rewind / Peek / Fetch (address list), _check_vec2ddata_add( &data, false ) );
}

void assert_vec2ddata_array_ptr(void)
{
  zVec2DData data;
  zVec2DArray array;
  int i;
  bool result;

  zAssert( zVec2DDataAssignArray (null pointer), !zVec2DDataAssignArray( &data, NULL ) );
  zVec2DArrayAlloc( &array, N );
  for( i=0; i<N; i++ )
    zVec2DCreate( zArrayElemNC(&array,i), i, i );
  zVec2DDataAssignArray( &data, &array );
  result = vec_data_test( &data );
  zVec2DDataDestroy( &data );
  zVec2DArrayFree( &array );
  zAssert( zVec2DData (array pointer), result );
}

void assert_vec2ddata_list_ptr(void)
{
  zVec2DData data;
  zVec2DList list;
  zVec2D v;
  int i;
  bool result;

  zAssert( zVec2DDataAssignList (null pointer), !zVec2DDataAssignList( &data, NULL ) );
  zListInit( &list );
  for( i=0; i<N; i++ )
    zVec2DListAdd( &list, zVec2DCreate( &v, i, i ) );
  zVec2DDataAssignList( &data, &list );
  result = vec_data_test( &data );
  zVec2DDataDestroy( &data );
  zVec2DListDestroy( &list );
  zAssert( zVec2DData (list pointer), result );
}

void assert_vec2ddata_addrlist_ptr(void)
{
  zVec2DData data;
  zVec2DArray array;
  zVec2DAddrList list;
  int i;
  bool result;

  zAssert( zVec2DDataAssignAddrList (null pointer), !zVec2DDataAssignAddrList( &data, NULL ) );
  zListInit( &list );
  zVec2DArrayAlloc( &array, N );
  for( i=0; i<N; i++ )
    zVec2DAddrListAdd( &list, zVec2DCreate( zArrayElemNC(&array,i), i, i ) );
  zVec2DDataAssignAddrList( &data, &list );
  result = vec_data_test( &data );
  zVec2DDataDestroy( &data );
  zVec2DAddrListDestroy( &list );
  zVec2DArrayFree( &array );
  zAssert( zVec2DData (address list pointer), result );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_vec2ddata_empty();
  assert_vec2ddata_array();
  assert_vec2ddata_array_direct();
  assert_vec2ddata_list();
  assert_vec2ddata_addrlist();
  assert_vec2ddata_add_visit();
  assert_vec2ddata_array_ptr();
  assert_vec2ddata_list_ptr();
  assert_vec2ddata_addrlist_ptr();
  return 0;
}
