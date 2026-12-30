#include <zeo/zeo.h>

#define N 100

bool vec_is_near(const zVec3D &v1, const zVec3D &v2)
{
  return zVec3DDist( &v1, &v2 ) < 1e-9;
}

/* common tests of moves of a list of N cells */
template<class T> bool check_list_move(T &list)
{
  T dest( std::move( list ) ), empty, dest2( std::move( empty ) );

  if( !list.isEmpty() || zListSize(&dest) != N || !dest2.isEmpty() || !empty.isEmpty() ) return false;
  if( dest.moveto( dest ) != &dest || zListSize(&dest) != N ) return false;
  if( dest.moveto( dest2 ) != &dest2 || !dest.isEmpty() || zListSize(&dest2) != N ) return false;
  if( dest2.moveto( &list ) != &list || !dest2.isEmpty() || zListSize(&list) != N ) return false;
  return true;
}

template<class L, class C, class V, class A> bool check_vec_list(void)
{
  L list, dest;
  A array( N );
  C *cp;
  V v;

  for( int i=0; i<N; i++ ){
    for( int j=0; j<(int)(sizeof(V)/sizeof(double)); j++ ) v.e[j] = zRandF(-10,10);
    *array[i] = v;
    if( !( cp = i % 2 ? list.add( v ) : list.add( &v ) ) || cp != zListHead(&list) || memcmp( &cp->data, &v, sizeof(V) ) != 0 ) return false;
  }
  for( int i=0; i<2; i++ ) /* the output is reused */
    if( list.clone( dest ) != &dest || list.clone( &dest ) != &dest || zListSize(&dest) != N ) return false;
  if( list.clone( list ) != &list || zListSize(&list) != N ) return false;
  if( !dest.find( *array[N/2] ) || memcmp( &dest.find( array[N/2] )->data, array[N/2], sizeof(V) ) != 0 ) return false;
  dest.sort();
  zListForEach( &dest, cp )
    if( cp != zListHead(&dest) && cp->data.e[0] > zListCellNext(cp)->data.e[0] ) return false;
  if( dest.fromArray( array ) != &dest || dest.fromArray( &array ) != &dest || zListSize(&dest) != N ) return false;
  if( dest.appendArray( array ) != &dest || dest.appendArray( &array ) != &dest || zListSize(&dest) != 3*N ) return false;
  dest.destroy();
  return dest.isEmpty() && check_list_move( list );
}

template<class L, class C, class V, class A, class O> bool check_vec_addrlist(int (* cmp)(C*,C*,void*))
{
  L list, dest;
  A array( N );
  O org;
  C *cp;

  for( int i=0; i<N; i++ ){
    for( int j=0; j<(int)(sizeof(V)/sizeof(double)); j++ ) array[i]->e[j] = zRandF(-10,10);
    if( !( cp = list.add( array[i] ) ) || cp->data != array[i] ) return false;
  }
  if( list.clone( dest ) != &dest || list.clone( &dest ) != &dest || zListSize(&dest) != N ) return false;
  dest.sort( cmp, NULL );
  zListForEach( &dest, cp )
    if( cp != zListHead(&dest) && cp->data->e[0] > zListCellNext(cp)->data->e[0] ) return false;
  if( dest.fromArray( &array ) != &dest || zListSize(&dest) != N ) return false;
  if( dest.appendArray( &array ) != &dest || zListSize(&dest) != 2*N ) return false;
  org.fromArray( &array );
  if( dest.fromList( &org ) != &dest || zListSize(&dest) != N ) return false;
  return check_list_move( list );
}

int cmp_addr2D(zVec2DAddrListCell *a, zVec2DAddrListCell *b, void *dummy)
{
  return a->data->c.x > b->data->c.x ? 1 : -1;
}

int cmp_addr3D(zVec3DAddrListCell *a, zVec3DAddrListCell *b, void *dummy)
{
  return a->data->c.x > b->data->c.x ? 1 : -1;
}

void assert_vec_list(void)
{
  zAssert( C++::zVec2DList, ( check_vec_list<zVec2DList,zVec2DListCell,zVec2D,zVec2DArray>() ) );
  zAssert( C++::zVec3DList, ( check_vec_list<zVec3DList,zVec3DListCell,zVec3D,zVec3DArray>() ) );
  zAssert( C++::zVec2DAddrList, ( check_vec_addrlist<zVec2DAddrList,zVec2DAddrListCell,zVec2D,zVec2DArray,zVec2DList>( cmp_addr2D ) ) );
  zAssert( C++::zVec3DAddrList, ( check_vec_addrlist<zVec3DAddrList,zVec3DAddrListCell,zVec3D,zVec3DArray,zVec3DList>( cmp_addr3D ) ) );
}

void assert_vec6d_list(void)
{
  zVec6DList list, dest;
  zVec6D v;
  bool result = true;

  for( int i=0; i<N; i++ ){
    for( int j=0; j<6; j++ ) v.e[j] = zRandF(-10,10);
    if( !( i % 2 ? list.add( v ) : list.add( &v ) ) || !zVec6DMatch( &zListHead(&list)->data, &v ) ) result = false;
  }
  for( int i=0; i<2; i++ )
    if( list.clone( dest ) != &dest || list.clone( &dest ) != &dest || zListSize(&dest) != N ) result = false;
  zAssert( C++::zVec6DList, result && check_list_move( list ) );
}

void assert_tri_list(void)
{
  zTri3DList list;
  zTri3D t, array[N];
  zVec3D v1( 0, 0, 0 ), v2( 1, 0, 0 ), v3( 0, 1, 0 ), ref( 0, 0, 1 );
  zTri3DListCell *cp;
  bool result = true;

  for( int i=0; i<N; i++ ){
    if( i % 2 ) t.create( &v1, &v2, &v3 ); else t.create( &v1, &v3, &v2 );
    if( !( i % 3 ? list.add( t ) : list.add( &t ) ) ) result = false;
  }
  list.align( ref );
  zListForEach( &list, cp )
    if( zVec3DInnerProd( zTri3DNorm(&cp->data), &ref ) <= 0 ) result = false;
  list.align( &ref );
  list.copyArray( array, N );
  for( int i=0; i<N; i++ )
    if( zVec3DInnerProd( zTri3DNorm(&array[i]), &ref ) <= 0 ) result = false;
  zAssert( C++::zTri3DList, result && check_list_move( list ) );
}

void assert_sphere_list(void)
{
  zSphere3DList list;
  zSphere3D sphere;
  zSphere3DListCell *cp;
  bool result = true;

  for( int i=0; i<N; i++ ){
    sphere.create( { zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) }, zRandF(0,5) );
    if( !( cp = i % 2 ? list.add( sphere ) : list.add( &sphere ) ) || cp != zListHead(&list) ||
        !zVec3DMatch( &cp->data.center, &sphere.center ) || cp->data.radius != sphere.radius ) result = false;
  }
  zAssert( C++::zSphere3DList, result && check_list_move( list ) );
}

void assert_aabox_list(void)
{
  zAABox3DList list;
  zAABox3D box;
  zVec3DOctree octree;
  zVec3D v;
  bool result = true;

  for( int i=0; i<N; i++ ){
    zAABox3DCreate( &box, 0, 0, 0, i+1, i+1, i+1 );
    if( !( i % 2 ? list.add( box ) : list.add( &box ) ) || zListHead(&list)->data.max.c.x != i+1 ) result = false;
  }
  if( !check_list_move( list ) ) result = false;
  octree.init( -10, -10, -10, 10, 10, 10, 1 );
  for( int i=0; i<N; i++ ){
    zVec3DCreate( &v, zRandF(-9,9), zRandF(-9,9), zRandF(-9,9) );
    zVec3DOctreeAddPoint( &octree, &v );
  }
  for( int i=0; i<2; i++ ) /* the output is reused */
    if( octree.toAABox3DList( &list ) <= 0 || octree.toAABox3DList( &list ) != zListSize(&list) ) result = false;
  zAssert( C++::zAABox3DList, result );
}

void assert_shape_list(void)
{
  zShape3D shape[N];
  zShape3DList list;
  zVec3D cp, ans( 6, 0, 1 );
  const zVec3D *v;
  double d;
  bool result = true;

  if( list.pop() || list.closest( { 6, 0, 3 }, &cp ) != HUGE_VAL || list.contigVert( { 3, 0, 5 }, &d ) ) result = false;
  for( int i=0; i<N; i++ ){
    shape[i].createBox( { 3.0*i, 0, 0 }, 2, 2, 2 );
    if( !list.push( &shape[i] ) ) result = false;
  }
  if( !zIsTol( list.closest( { 6, 0, 3 }, &cp ) - 2, 1e-9 ) || !vec_is_near( cp, ans ) ) result = false;
  if( list.contigVert( { 3.1, 0.1, 5 }, &d ) || d != HUGE_VAL ) result = false; /* no polyhedron */
  shape[1].toPH();
  shape[2].toPH();
  if( !( v = list.contigVert( { 3.1, 0.1, 5 }, &d ) ) || list.contigVert( { 3.1, 0.1, 5 } ) != v || !vec_is_near( *v, { 4, 1, 1 } ) ) result = false;
  shape[1].createBox( { 3, 0, 0 }, 2, 2, 2 );
  if( !check_list_move( list ) ) result = false;
  if( list.pop() != &shape[N-1] || zListSize(&list) != N-1 ) result = false;
  list.destroy();
  zAssert( C++::zShape3DList, result && list.isEmpty() && shape[0].com == &zeo_shape3d_box_com );
}

void assert_voronoi_list(void)
{
  zVec2DData data( N );
  zDelaunayTri2DList tl;
  zVoronoi2DList vl;
  bool result = true;

  for( int i=0; i<N; i++ )
    data.add( zVec2D( zRandF(-10,10), zRandF(-10,10) ) );
  if( !zeo::delaunayTriangulate( &data, &tl ) || !zeo::voronoiDiagram( &data, &vl ) ) result = false;
  zDelaunayTri2DList tl2( std::move( tl ) );
  if( !tl.isEmpty() || tl2.isEmpty() || tl2.moveto( tl ) != &tl || tl.isEmpty() ) result = false;
  if( !check_list_move( vl ) ) result = false;
  zAssert( C++::zDelaunayTri2DList + zVoronoi2DList, result );
}

template<class A, class T> bool check_array(void)
{
  A array( N ), dest;
  T buf[2];

  zNameSet( array[0], "first" );
  zNameSet( array[N-1], "last" ); /* the others are left empty */
  A array2( std::move( array ) );
  if( zArraySize(&array) != 0 || zArraySize(&array2) != N || strcmp( zName(array2[N-1]), "last" ) != 0 ) return false;
  dest.alloc( 2 );
  zNameSet( dest[1], "previous" );
  array2.moveto( array2 );
  array2.moveto( dest );
  if( zArraySize(&array2) != 0 || zArraySize(&dest) != N || strcmp( zName(dest[0]), "first" ) != 0 ) return false;
  if( dest.alloc( 3 ) != &dest || zArraySize(&dest) != 3 || zNamePtr(dest[0]) ) return false;
  zNameSet( dest[2], "third" );
  zNameSet( &buf[0], "assigned" );
  dest.assign( 2, buf ); /* elements of an assigned buffer are not destroyed */
  dest._free();
  return zArraySize(&dest) == 0 && strcmp( zName(&buf[0]), "assigned" ) == 0;
}

void assert_array(void)
{
  zMultiShape3D ms;
  bool result = true;

  zAssert( C++::zShape3DArray, ( check_array<zShape3DArray,zShape3D>() ) );
  zAssert( C++::zOpticalInfoArray, ( check_array<zOpticalInfoArray,zOpticalInfo>() ) );
  zAssert( C++::zTextureArray, ( check_array<zTextureArray,zTexture>() ) );
  for( int i=0; i<2; i++ ){ /* the previous contents are destroyed */
    if( !ms.allocShapeArray( 2 ) || !ms.allocOpticArray( 2 ) || !ms.allocTextureArray( 2 ) ) result = false;
    ms.shape(0)->createBox( { 0, 0, 0 }, 1, 1, 1 );
    zNameSet( ms.shape(0), "shape" );
    zNameSet( zMultiShape3DOptic(&ms,0), "optic" );
    zNameSet( zMultiShape3DTexture(&ms,0), "texture" );
  }
  zAssert( C++::zMultiShape3D::allocShapeArray + allocOpticArray + allocTextureArray, result );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_vec_list();
  assert_vec6d_list();
  assert_tri_list();
  assert_sphere_list();
  assert_aabox_list();
  assert_shape_list();
  assert_voronoi_list();
  assert_array();
  return 0;
}
