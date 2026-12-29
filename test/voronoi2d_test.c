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

/* point sets for the tests of degenerate cases */
enum{ DATA_RAND, DATA_GRID, DATA_GRID_ROTATED, DATA_CIRCLE, DATA_DUPLICATE, DATA_SHARP, DATA_TYPE_NUM };

#define NG 7

/* generate a set of points, and return the number of points different from each other. */
int data_gen(zVec2DData *data, int type)
{
  zVec2D v, w;
  double angle = zRandF( -zPI, zPI );
  bool used[NG*NG];
  int i, j, n = 0;

  zVec2DDataInitArray( data, NG*NG );
  for( i=0; i<NG*NG; i++ ) used[i] = false;
  for( i=0; i<NG*NG; i++ ){
    j = type == DATA_DUPLICATE ? zRandI( 0, NG*NG-1 ) : i;
    zVec2DCreate( &v, j / NG, j % NG );
    if( type == DATA_RAND ) zVec2DCreate( &v, zRandF(-10,10), zRandF(-10,10) );
    if( type == DATA_GRID_ROTATED ){
      zVec2DCopy( &v, &w );
      zVec2DRot( &w, angle, &v );
    }
    if( type == DATA_CIRCLE ) zVec2DCreate( &v, cos(zPIx2*i/(NG*NG)), sin(zPIx2*i/(NG*NG)) );
    if( type == DATA_SHARP ) zVec2DCreate( &v, i, i == 0 ? 0 : zRandF(-0.01,0.01) );
    if( !used[j] ) n++;
    used[j] = true;
    zVec2DDataAdd( data, &v );
  }
  return n;
}

/* check adjacency, orientation, emptiness of circumcircles, and the number and the area of triangles. */
bool check_delaunay(zVec2DData *data, zDelaunayTri2DList *tl, int n)
{
  zDelaunayTri2DListCell *tc;
  zDelaunayTri2D *a;
  zPG2D ch;
  zVec2D *v;
  double area = 0, area_ch;
  int i, j, nb = 0;
  bool result = true;

  zListForEach( tl, tc ){
    if( zVec2DOrient2D( zTri2DVert(&tc->data.t,0), zTri2DVert(&tc->data.t,1), zTri2DVert(&tc->data.t,2) ) <= 0 ) result = false;
    area += zTri2DArea( &tc->data.t );
    zVec2DDataRewind( data );
    while( ( v = zVec2DDataFetch( data ) ) )
      if( zVec2DInCircle2D( zTri2DVert(&tc->data.t,0), zTri2DVert(&tc->data.t,1), zTri2DVert(&tc->data.t,2), v ) > 0 ) result = false;
    for( i=0; i<3; i++ ){
      if( !( a = tc->data.adj[i] ) ){
        nb++;
        zVec2DDataRewind( data );
        while( ( v = zVec2DDataFetch( data ) ) )
          if( zVec2DOrient2D( zTri2DVert(&tc->data.t,i), zTri2DVertNext(&tc->data.t,i), v ) < 0 ) result = false;
        continue;
      }
      for( j=0; j<3 && a->adj[j]!=&tc->data; j++ );
      if( j == 3 || zTri2DVert(&a->t,j) != zTri2DVertNext(&tc->data.t,i) || zTri2DVertNext(&a->t,j) != zTri2DVert(&tc->data.t,i) ) result = false;
    }
  }
  if( zListSize(tl) != 2 * n - 2 - nb ) result = false;
  zVec2DDataConvexHull( data, &ch );
  area_ch = zPG2DArea( &ch );
  zPG2DDestroy( &ch );
  return result && zIsTol( area - area_ch, 1e-10 * area_ch );
}

/* check if b is on the right side of a, or is parallel to it, where a and b are differences from node.
 * Nodes of thin triangles are far away from the seeds, so that the rounding errors of a and b are
 * proportional to the magnitude of the node. */
bool check_turn(zVec2D *a, zVec2D *b, zVec2D *node)
{
  double na, nb, err;

  na = zVec2DNorm( a );
  nb = zVec2DNorm( b );
  err = 16 * DBL_EPSILON * zVec2DNorm( node );
  return zVec2DOuterProd( a, b ) <= 1e-10 * ( 1 + na ) * ( 1 + nb ) + err * ( na + nb + err );
}

zVoronoi2DLoopCell *loop_next(zVoronoi2DLoop *loop, zVoronoi2DLoopCell *lc)
{
  return zListCellNext(lc) == zListRoot(loop) ? zListTail(loop) : zListCellNext(lc);
}

/* check if each Voronoi cell is a clockwise convex polygon that contains the seed. */
bool check_cell(zVoronoi2DList *vl)
{
  zVoronoi2DCell *vc;
  zVoronoi2DLoopCell *lc, *lc1, *lc2;
  zVec2D d, e1, e2;

  zListForEach( vl, vc )
    zListForEach( &vc->data.loop, lc ){
      lc1 = loop_next( &vc->data.loop, lc );
      lc2 = loop_next( &vc->data.loop, lc1 );
      zVec2DSub( &lc1->data.node, &lc->data.node, &e1 );
      zVec2DSub( &lc2->data.node, &lc1->data.node, &e2 );
      zVec2DSub( vc->data.seed, &lc->data.node, &d );
      if( !check_turn( &e1, &d, &lc->data.node ) || !check_turn( &e1, &e2, &lc1->data.node ) ) return false;
    }
  return true;
}

void assert_degenerate_cases(void)
{
  zVec2DData data;
  zDelaunayTri2DList tl;
  zVoronoi2DList vl;
  int i, type, n;
  bool result_d = true, result_v = true, result_c = true;

  for( i=0; i<20; i++ )
    for( type=0; type<DATA_TYPE_NUM; type++ ){
      n = data_gen( &data, type );
      if( !zVec2DDataDelaunayTriangulate( &data, &tl ) || !check_delaunay( &data, &tl, n ) ) result_d = false;
      if( !zVec2DDataVoronoiDiagram( &data, &vl ) || zListSize(&vl) != n ||
          !check_loop_size( &vl ) || !check_node( &data, &vl ) ) result_v = false;
      if( !check_cell( &vl ) ) result_c = false;
      zDelaunayTri2DListDestroy( &tl );
      zVoronoi2DListDestroy( &vl );
      zVec2DDataDestroy( &data );
    }
  zAssert( zVec2DDataDelaunayTriangulate, result_d );
  zAssert( zVec2DDataVoronoiDiagram (degenerate cases), result_v );
  zAssert( zVec2DDataVoronoiDiagram (shapes of cells), result_c );
}

/* triangulation does not exist for collinear or coincident points. */
void assert_collinear(void)
{
  zVec2DData data;
  zDelaunayTri2DList tl;
  zVoronoi2DList vl;
  zVec2D v;
  int i, k;
  bool result = true;

  zEchoOff();
  for( k=0; k<3; k++ ){ /* empty, coincident and collinear */
    zVec2DDataInitArray( &data, N );
    for( i=0; k>0 && i<N; i++ )
      zVec2DDataAdd( &data, zVec2DCreate( &v, (k-1)*i, 2*(k-1)*i ) );
    if( zVec2DDataDelaunayTriangulate( &data, &tl ) || !zListIsEmpty( &tl ) ) result = false;
    if( zVec2DDataVoronoiDiagram( &data, &vl ) || !zListIsEmpty( &vl ) ) result = false;
    zVec2DDataDestroy( &data );
  }
  zEchoOn();
  zAssert( zVec2DDataDelaunayTriangulate + zVec2DDataVoronoiDiagram (collinear points), result );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_voronoi2d();
  assert_degenerate_cases();
  assert_collinear();
  return 0;
}
