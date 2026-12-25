#include <zeo/zeo_voronoi2d.h>

#define N 50

void data_gen_rand(zVec2DData *data)
{
  zVec2D v;
  int i;

  zVec2DDataInitArray( data, N );
  for( i=0; i<N; i++ )
    zVec2DDataAdd( data, zVec2DCreate( &v, zRandF(-10,10), zRandF(-10,10) ) );
}

/* check if the size of the loop of each Voronoi cell coincides with the actual number of nodes. */
bool check_loop_size(zVoronoi2DList *vl)
{
  zVoronoi2DCell *vc;
  zVoronoi2DLoopCell *lc;
  int count;

  zListForEach( vl, vc ){
    count = 0;
    zListForEach( &vc->data.loop, lc ) count++;
    if( count == 0 || zListSize(&vc->data.loop) != count ) return false;
  }
  return true;
}

/* check if nodes of each Voronoi cell are equidistant from the seed and the closest other seed. */
bool check_node(zVec2DData *data, zVoronoi2DList *vl)
{
  zVoronoi2DCell *vc;
  zVoronoi2DLoopCell *lc;
  double d;

  zListForEach( vl, vc ){
    zListForEach( &vc->data.loop, lc ){
      d = zVec2DDist( vc->data.seed, &lc->data.node );
      if( !zIsTol( zVec2DDataNN( data, &lc->data.node, NULL ) - d, 1e-6 * ( 1 + d ) ) ) return false;
    }
  }
  return true;
}

void assert_voronoi2d(void)
{
  zVec2DData data;
  zVoronoi2DList vl;
  bool result, result_loop, result_node;

  data_gen_rand( &data );
  result = zVec2DDataVoronoiDiagram( &data, &vl ) && zListSize(&vl) == N;
  result_loop = check_loop_size( &vl );
  result_node = check_node( &data, &vl );
  zVoronoi2DListDestroy( &vl );
  zVec2DDataDestroy( &data );
  zAssert( zVec2DDataVoronoiDiagram, result && result_node );
  zAssert( zVec2DDataVoronoiDiagram (size of loops), result_loop );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_voronoi2d();
  return 0;
}
