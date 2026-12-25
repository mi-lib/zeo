#include <zeo/zeo_vec3d_data.h>

#define N 1000

void vec_gen_rand(zVec3D &v)
{
  v.create( zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
}

void array_gen_rand(zVec3DArray &array, int n)
{
  array._free();
  array.alloc( n );
  for( int i=0; i<n; i++ ) vec_gen_rand( *array.get(i) );
}

/* check if a tree consists of the same vectors with an array in the same order. */
bool tree_check(const zVec3DTree &tree, zVec3DArray &array)
{
  zVec3DArray result;

  if( (int)tree.size != zArraySize(&array) || tree.toArray( &result ) != &result ) return false;
  for( int i=0; i<zArraySize(&array); i++ )
    if( !zVec3DMatch( result.get(i), array.get(i) ) ) return false;
  return true;
}

void assert_tree_construct()
{
  zVec3DTree tree;
  zVec3DData vicinity;
  zVec3D v;

  vec_gen_rand( v );
  zAssert( C++::zVec3DTree::zVec3DTree, tree.isEmpty() && tree.isLeaf() && tree.part( v ) == &tree );
  zAssert( C++::zVec3DTree::nearestNeighbor + vicinity (empty), !tree.nearestNeighbor( v ) &&
    tree.vicinity( v, HUGE_VAL, &vicinity ) == &vicinity && vicinity.size() == 0 );
  zVec3DTree *node = tree.addPoint( v );
  zAssert( C++::zVec3DTree::addPoint, node == &tree && !tree.isEmpty() && tree.isLeaf() &&
    zVec3DMatch( tree.nearestNeighbor( v ), &v ) );
  tree.addPoint( &v );
  zAssert( C++::zVec3DTree::isLeaf, tree.size == 2 && !tree.isLeaf() );
  tree.destroy();
  zAssert( C++::zVec3DTree::destroy, tree.isEmpty() && tree.isLeaf() );
}

zVec3DTree tree_generate(const zVec3DArray &array)
{
  zVec3DTree tree;
  tree.fromArray( array );
  return tree;
}

void assert_tree_move()
{
  zVec3DArray array;
  zVec3D v;

  array_gen_rand( array, N );
  zVec3DTree src = tree_generate( array );
  zVec3DTree dest( std::move( src ) );
  zAssert( C++::zVec3DTree::zVec3DTree (move), src.isEmpty() && src.isLeaf() && tree_check( dest, array ) );
  vec_gen_rand( v );
  dest.addPoint( v );
  array.add( &v );
  src.addPoint( v );
  zAssert( C++::zVec3DTree (operations after move), tree_check( dest, array ) &&
    src.size == 1 && zVec3DMatch( src.nearestNeighbor( v ), &v ) );
}

void assert_tree_search()
{
  zVec3DArray array;
  zVec3DTree tree, *nn_tree;
  zVec3DData vicinity_tree, vicinity_data;
  zVec3D v, *nn;
  bool result_nn = true, result_vicinity = true, result_part = true;
  const double radius = 5;

  array_gen_rand( array, N );
  zVec3DData data( &array );
  tree.fromArray( array );
  const zVec3DTree &treeref = tree;
  for( int i=0; i<10; i++ ){
    vec_gen_rand( v );
    double dist = data.nearestNeighbor( &v, &nn );
    if( !zIsTiny( treeref.nearestNeighbor( v, &nn_tree ) - dist ) ||
        !zVec3DMatch( &nn_tree->data.point, nn ) ||
        !zVec3DMatch( treeref.nearestNeighbor( &v ), nn ) ) result_nn = false;
    if( treeref.part( v ) == NULL || treeref.part( &v ) != treeref.part( v ) ) result_part = false;
    /* the previous result in vicinity_tree is to be destroyed */
    if( treeref.vicinity( v, radius, &vicinity_tree ) != &vicinity_tree ) result_vicinity = false;
    zVec3DDataDestroy( &vicinity_data );
    data.vicinity( &v, radius, &vicinity_data );
    if( vicinity_tree.size() != vicinity_data.size() ) result_vicinity = false;
    vicinity_tree.rewind();
    while( ( nn = vicinity_tree.fetch() ) )
      if( zVec3DDist( nn, &v ) >= radius || !data.find( nn ) ) result_vicinity = false;
  }
  zAssert( C++::zVec3DTree::nearestNeighbor, result_nn );
  zAssert( C++::zVec3DTree::vicinity, result_vicinity );
  zAssert( C++::zVec3DTree::part, result_part );
}

void assert_tree_convert()
{
  zVec3DArray array, array_out;
  zVec3DList list;
  zVec3DTree tree;
  bool result = true;

  /* previous trees, arrays and lists are to be destroyed */
  for( int i=0; i<2; i++ ){
    array_gen_rand( array, N - i );
    if( tree.fromArray( &array ) != &tree || !tree_check( tree, array ) ||
        tree.toArray( &array_out ) != &array_out || zArraySize(&array_out) != N - i ) result = false;
  }
  zAssert( C++::zVec3DTree::fromArray + toArray, result );

  zVec3DData data( &array );
  zAssert( C++::zVec3DTree::fromData, tree.fromData( &data ) == &tree && tree_check( tree, array ) );
  zVec3DData data_out( N );
  zAssert( C++::zVec3DTree::toData, tree.toData( &data_out ) == &data_out && data_out.size() == data.size() );
  zAssert( C++::zVec3DTree::addData, tree.addData( &data ) == &tree && (int)tree.size == 2 * data.size() );

  result = true;
  tree.fromArray( array );
  for( int i=0; i<2; i++ )
    if( tree.toList( &list ) != &list || zListSize(&list) != zArraySize(&array) ) result = false;
  if( tree.fromList( list ) != &tree || (int)tree.size != zListSize(&list) ) result = false;
  for( int i=0; i<zArraySize(&array); i++ )
    if( !zVec3DMatch( tree.nearestNeighbor( array.get(i) ), array.get(i) ) ) result = false;
  zVec3DListDestroy( &list );
  zAssert( C++::zVec3DTree::fromList + toList, result );
}

int main(void)
{
  zRandInit();
  assert_tree_construct();
  assert_tree_move();
  assert_tree_search();
  assert_tree_convert();
  return 0;
}
