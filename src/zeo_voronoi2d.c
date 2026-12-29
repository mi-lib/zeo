/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_voronoi2d - 2D Voronoi diagram.
 */

#include <stddef.h>
#include <zeo/zeo_voronoi2d.h>

/* *** 2D Delaunay triangulation *** */

/* create a 2D triangle for Delaunay triangulation */
static zDelaunayTri2D *_zDelaunayTri2DCreate(zDelaunayTri2D *t, zVec2D *v1, zVec2D *v2, zVec2D *v3, zDelaunayTri2D *t1, zDelaunayTri2D *t2, zDelaunayTri2D *t3)
{
  zTri2DCreate( &t->t, v1, v2, v3 );
  t->adj[0] = t1;
  t->adj[1] = t2;
  t->adj[2] = t3;
  return t;
}

/* find index of the edge shared with the specified adjacent 2D triangle for Delaunay triangulation */
static int _zDelaunayTri2DFindAdj(zDelaunayTri2D *t, zDelaunayTri2D *at)
{
  int i;

  for( i=0; i<3; i++ )
    if( t->adj[i] == at ) return i;
  return -1; /* not bound */
}

#ifdef DEBUG
/* print out a 2D triangle to the current position of a file (for debug) */
static void _zDelaunayTri2DFPrint(FILE *fp, zDelaunayTri2D *t)
{
  fprintf( fp, "<DelaunayTri2D> %p\n", t );
  fprintf( fp, " vert #0: %p\n", zTri2DVert(&t->t,0) );
  fprintf( fp, " vert #1: %p\n", zTri2DVert(&t->t,1) );
  fprintf( fp, " vert #2: %p\n", zTri2DVert(&t->t,2) );
  fprintf( fp, " adj  #0: %p\n", t->adj[0] );
  fprintf( fp, " adj  #1: %p\n", t->adj[1] );
  fprintf( fp, " adj  #2: %p\n", t->adj[2] );
}
#endif

/* find index of a vertex of a 2D triangle for Delaunay triangulation */
static int _zDelaunayTri2DFindVert(const zDelaunayTri2D *t, const zVec2D *v)
{
  int i;

  for( i=0; i<3; i++ )
    if( zTri2DVert(&t->t,i) == v ) return i;
  return -1; /* not a vertex */
}

/* The outside of the convex hull is filled with outer triangles, each of which consists of an edge of
 * the convex hull and the vertex at infinity. The latter is identified only by the pointer inf. All
 * triangles including outer ones are in counterclockwise order, and have three adjacent triangles. */

/* check if a 2D point is in conflict with a 2D triangle for Delaunay triangulation, namely, if it is
 * strictly inside of the circumcircle of the triangle. The circumcircle of an outer triangle is the
 * open half plane beyond the edge of the convex hull and the inside of the edge. */
static bool _zDelaunayTri2DIsConflict(const zDelaunayTri2D *t, const zVec2D *p, const zVec2D *inf)
{
  const zVec2D *a, *b;
  int i, o;

  if( ( i = _zDelaunayTri2DFindVert( t, inf ) ) < 0 )
    return zVec2DInCircle2D( zTri2DVert(&t->t,0), zTri2DVert(&t->t,1), zTri2DVert(&t->t,2), p ) > 0;
  a = zTri2DVert( &t->t, (i+1)%3 );
  b = zTri2DVert( &t->t, (i+2)%3 );
  if( ( o = zVec2DOrient2D( a, b, p ) ) != 0 ) return o > 0;
  return a->c.x != b->c.x ?
    ( a->c.x < p->c.x ) == ( p->c.x < b->c.x ) && p->c.x != a->c.x && p->c.x != b->c.x :
    ( a->c.y < p->c.y ) == ( p->c.y < b->c.y ) && p->c.y != a->c.y && p->c.y != b->c.y;
}

/* find a 2D triangle that includes a specified point for Delaunay triangulation, walking from the head
 * of a list. If the point is outside of the convex hull, an outer triangle beyond the edge of which
 * the point is located is found. */
static zDelaunayTri2D *_zDelaunayTri2DListFind(zDelaunayTri2DList *tl, const zVec2D *p, const zVec2D *inf)
{
  zDelaunayTri2D *t;
  int i;

  t = &zListHead(tl)->data;
  if( ( i = _zDelaunayTri2DFindVert( t, inf ) ) >= 0 ) t = t->adj[(i+1)%3];
  do{
    for( i=0; i<3; i++ )
      if( zVec2DOrient2D( zTri2DVert(&t->t,i), zTri2DVertNext(&t->t,i), p ) < 0 ){
        t = t->adj[i];
        break;
      }
  } while( i < 3 && _zDelaunayTri2DFindVert( t, inf ) < 0 );
  return t;
}

/* add a new 2D triangle to a list for Delaunay triangulation */
static zDelaunayTri2DListCell *_zDelaunayTri2DListAdd(zDelaunayTri2DList *tl)
{
  zDelaunayTri2DListCell *tc;

  if( !( tc = zAlloc( zDelaunayTri2DListCell, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  zListInsertHead( tl, tc );
  return tc;
}

/* cell of a list that has a specified 2D triangle */
#define _zDelaunayTri2DListCell(t) ( (zDelaunayTri2DListCell *)( (char *)(t) - offsetof( zDelaunayTri2DListCell, data ) ) )

/* delete a 2D triangle from a list for Delaunay triangulation */
static void _zDelaunayTri2DListDelete(zDelaunayTri2DList *tl, zDelaunayTri2D *t)
{
  zDelaunayTri2DListCell *tc;

  tc = _zDelaunayTri2DListCell( t );
  zListPurge( tl, tc );
  free( tc );
}

/* print out 2D triangles of a list to the current position of a file (for debug) */
void zDelaunayTri2DListFPrint(FILE *fp, const zDelaunayTri2DList *tl)
{
  zDelaunayTri2DListCell *tc;

  zListForEach( tl, tc ){
    zVec2DValueNLFPrint( fp, zTri2DVert(&tc->data.t,0) );
    zVec2DValueNLFPrint( fp, zTri2DVert(&tc->data.t,1) );
    zVec2DValueNLFPrint( fp, zTri2DVert(&tc->data.t,2) );
    zVec2DValueNLFPrint( fp, zTri2DVert(&tc->data.t,0) );
    fprintf( fp, "\n" );
  }
}

/* create the initial 2D triangle from the first three points that are not collinear, and the outer
 * triangles around it for Delaunay triangulation. */
static bool _zDelaunay2DCreateInitial(zDelaunayTri2DList *tl, zVec2DData *data, zVec2D *inf)
{
  zVec2D *v[3], *p;
  zDelaunayTri2DListCell *tc[4];
  int i, o = 0;

  v[0] = v[1] = v[2] = NULL;
  zVec2DDataRewind( data );
  while( !v[2] && ( p = zVec2DDataFetch( data ) ) ){
    if( !v[0] ) v[0] = p;
    else
    if( !v[1] ){
      if( !zVec2DMatch( v[0], p ) ) v[1] = p;
    } else
    if( ( o = zVec2DOrient2D( v[0], v[1], p ) ) != 0 ) v[2] = p;
  }
  if( !v[0] ){
    ZRUNERROR( ZEO_ERR_EMPTYSET );
    return false;
  }
  if( !v[1] ){
    ZRUNERROR( ZEO_ERR_CH_DEG1 );
    return false;
  }
  if( !v[2] ){
    ZRUNERROR( ZEO_ERR_CH_DEG2 );
    return false;
  }
  if( o < 0 ) zSwap( zVec2D*, v[1], v[2] );
  for( i=0; i<4; i++ )
    if( !( tc[i] = _zDelaunayTri2DListAdd( tl ) ) ) return false;
  for( i=0; i<3; i++ ) /* outer triangles */
    _zDelaunayTri2DCreate( &tc[i]->data, v[(i+1)%3], v[i], inf, &tc[3]->data, &tc[(i+2)%3]->data, &tc[(i+1)%3]->data );
  _zDelaunayTri2DCreate( &tc[3]->data, v[0], v[1], v[2], &tc[0]->data, &tc[1]->data, &tc[2]->data );
  return true;
}

/* update a list of 2D triangles for Delaunay triangulation
 *
 * Triangles in conflict with the point are replaced by those composed of the point and the edges of
 * the polygon that the former forms. The polygon is star-shaped with respect to the point and has no
 * vertices inside, so that the triangles in it form a tree. The boundary of the polygon is tracked
 * counterclockwise by traversing the tree, where a triangle is deleted when leaving it. The link from
 * a parent to a child is cut when entering the child, in order to identify the parent. */
static bool _zDelaunay2DUpdate(zDelaunayTri2DList *tl, zVec2D *p, const zVec2D *inf)
{
  zDelaunayTri2D *t, *a, *root, *first = NULL, *last = NULL;
  zDelaunayTri2DListCell *tc;
  zVec2D *v;
  int i, ia, count = 0; /* number of processed edges of the root */

  root = t = _zDelaunayTri2DListFind( tl, p, inf );
  for( i=0; i<3; i++ ) /* ignore a point that coincides with a vertex */
    if( ( v = zTri2DVert(&t->t,i) ) != inf && zVec2DMatch( v, p ) ) return true;
  i = 0;
  while( t != root || count < 3 ){
    a = t->adj[i];
    v = zTri2DVertNext( &t->t, i );
    if( ( ia = _zDelaunayTri2DFindAdj( a, t ) ) < 0 ){ /* back to the parent */
      _zDelaunayTri2DListDelete( tl, t );
      t = a;
      i = _zDelaunayTri2DFindVert( t, v );
    } else
    if( _zDelaunayTri2DIsConflict( a, p, inf ) ){ /* enter a child */
      t->adj[i] = NULL;
      t = a;
      i = ( ia + 1 ) % 3;
      continue;
    } else{ /* edge on the boundary */
      if( !( tc = _zDelaunayTri2DListAdd( tl ) ) ) return false;
      _zDelaunayTri2DCreate( &tc->data, zTri2DVert(&t->t,i), v, p, a, NULL, last );
      a->adj[ia] = &tc->data;
      if( last )
        last->adj[1] = &tc->data;
      else
        first = &tc->data;
      last = &tc->data;
    }
    if( t == root ) count++;
    i = ( i + 1 ) % 3;
  }
  _zDelaunayTri2DListDelete( tl, root );
  first->adj[2] = last;
  last->adj[1] = first;
  return true;
}

/* 2D Delaunay triangulation with outer triangles */
static bool _zDelaunay2DTriangulate(zDelaunayTri2DList *tl, zVec2DData *data, zVec2D *inf)
{
  zVec2D *v;

  zListInit( tl );
  if( !_zDelaunay2DCreateInitial( tl, data, inf ) ) goto FAILURE;
  zVec2DDataRewind( data );
  while( ( v = zVec2DDataFetch( data ) ) )
    if( !_zDelaunay2DUpdate( tl, v, inf ) ) goto FAILURE;
  return true;

 FAILURE:
  zDelaunayTri2DListDestroy( tl );
  return false;
}

/* purge the outer 2D triangles from the list for Delaunay triangulation */
static void _zDelaunay2DPurgeOuter(zDelaunayTri2DList *tl, const zVec2D *inf)
{
  zDelaunayTri2DListCell *tc, *tmp;
  zDelaunayTri2D *a;
  int i;

  zListForEach( tl, tc )
    if( ( i = _zDelaunayTri2DFindVert( &tc->data, inf ) ) >= 0 ){
      a = tc->data.adj[(i+1)%3]; /* across the edge of the convex hull */
      a->adj[_zDelaunayTri2DFindAdj(a,&tc->data)] = NULL;
      tmp = tc;
      tc = zListCellPrev( tc );
      zListPurge( tl, tmp );
      free( tmp );
    }
}

/* 2D Delaunay triangulation */
bool zVec2DDataDelaunayTriangulate(zVec2DData *data, zDelaunayTri2DList *tl)
{
  zVec2D inf; /* only the pointer is used */

  zVec2DCreate( &inf, 0, 0 );
  if( !_zDelaunay2DTriangulate( tl, data, &inf ) ) return false;
  _zDelaunay2DPurgeOuter( tl, &inf );
  return true;
}

/* circumcenter of a 2D triangle in counterclockwise order. A triangle that is too thin to find it
 * accurately does not fail, but has it at a point sufficiently distant in the same direction. */
static void _zDelaunayTri2DCircumcenter(const zDelaunayTri2D *t, zVec2D *c)
{
  zVec2D *v, u, w;
  double r[3], d;
  int i;

  for( i=0; i<3; i++ )
    r[i] = zVec2DSqrDist( zTri2DVert(&t->t,(i+1)%3), zTri2DVert(&t->t,(i+2)%3) );
  i = r[0] >= r[1] ? ( r[0] >= r[2] ? 0 : 2 ) : ( r[1] >= r[2] ? 1 : 2 );
  v = zTri2DVert( &t->t, i ); /* vertex of the largest angle */
  _zVec2DSub( zTri2DVert(&t->t,(i+1)%3), v, &u );
  _zVec2DSub( zTri2DVert(&t->t,(i+2)%3), v, &w );
  d = _zVec2DOuterProd( &u, &w );
  d = 0.5 / zMax( d, DBL_EPSILON * r[i] );
  c->c.x = v->c.x + ( r[(i+2)%3]*w.c.y - r[(i+1)%3]*u.c.y ) * d;
  c->c.y = v->c.y + ( r[(i+1)%3]*u.c.x - r[(i+2)%3]*w.c.x ) * d;
}

/* print 2D Voronoi diagram from a set of 2D Delaunay triangles */
void zDelaunayTri2DListVoronoi2DFPrint(FILE *fp, const zDelaunayTri2DList *tl)
{
  zVec2D c, ca;
  zDelaunayTri2DListCell *tc;
  int i;

  zListForEach( tl, tc ){
    _zDelaunayTri2DCircumcenter( &tc->data, &c );
    for( i=0; i<3; i++ ){
      if( !tc->data.adj[i] ) continue;
      _zDelaunayTri2DCircumcenter( tc->data.adj[i], &ca );
      zVec2DValueNLFPrint( fp, &c );
      zVec2DValueNLFPrint( fp, &ca );
      fprintf( fp, "\n" );
    }
  }
}

/* *** 2D Voronoi diagram *** */

/* destroy a list of 2D Voronoi cells */
void zVoronoi2DListDestroy(zVoronoi2DList *vl)
{
  zVoronoi2DCell *vc;

  while( !zListIsEmpty( vl ) ){
    zListDeleteHead( vl, &vc );
    zListDestroy( zVoronoi2DLoopCell, &vc->data.loop );
    zFree( vc );
  }
}

/* add a new 2D Voronoi cell to a list */
static zVoronoi2DCell *_zVoronoi2DListAdd(zVoronoi2DList *vl, zVec2D *seed)
{
  zVoronoi2DCell *vc;

  if( !( vc = zAlloc( zVoronoi2DCell, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  vc->data.seed = seed;
  zListInit( &vc->data.loop );
  zListInsertHead( vl, vc );
  return vc;
}

/* add a node of a 2D Voronoi cell */
static zVoronoi2DLoopCell *_zVoronoi2DCellAddLoop(zVoronoi2DData *vd, zDelaunayTri2D *t, zDelaunayTri2D *a, zVec2D *node)
{
  zVoronoi2DLoopCell *lc;

  if( !( lc = zAlloc( zVoronoi2DLoopCell, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  lc->data.t[0] = t;
  lc->data.t[1] = a;
  zVec2DCopy( node, &lc->data.node );
  zListInsertHead( &vd->loop, lc );
  return lc;
}

/* 2D Voronoi node of a triangle. That of an outer triangle is put on the unbounded edge that is dual to
 * the edge of the convex hull, with a distance not less than size. The true value is returned if the
 * triangle is an outer triangle, and the outward normal vector of the edge is put into n. */
static bool _zVoronoi2DNode(const zDelaunayTri2D *t, const zVec2D *inf, double size, zVec2D *node, zVec2D *n)
{
  zVec2D *a, *b, m, d;
  double s;
  int i;

  if( ( i = _zDelaunayTri2DFindVert( t, inf ) ) < 0 ){
    _zDelaunayTri2DCircumcenter( t, node );
    return false;
  }
  a = zTri2DVert( &t->t, (i+1)%3 );
  b = zTri2DVert( &t->t, (i+2)%3 );
  _zVec2DCreate( n, a->c.y - b->c.y, b->c.x - a->c.x );
  zVec2DNormalizeNCDRC( n );
  zVec2DMid( a, b, &m );
  /* the node has to be beyond the origin of the unbounded edge. */
  _zDelaunayTri2DCircumcenter( t->adj[(i+1)%3], node );
  _zVec2DSub( node, &m, &d );
  s = _zVec2DInnerProd( &d, n );
  zVec2DCat( &m, 2 * zMax( s, 0 ) + size, n, node );
  return true;
}

/* 2D Voronoi node between those of two outer triangles that share a seed. It makes the cell convex and
 * contain the seed. */
static void _zVoronoi2DNodeCorner(const zVec2D *seed, const zVec2D *node1, const zVec2D *n1, const zVec2D *node2, const zVec2D *n2, zVec2D *node)
{
  zVec2D d;

  if( _zVec2DInnerProd( n1, n2 ) >= 0 ){
    _zVec2DAdd( n1, n2, &d );
  } else{ /* a sharp corner. The left side of the clockwise path from node1 to node2 is outward. */
    _zVec2DCreate( &d, n1->c.y - n2->c.y, n2->c.x - n1->c.x );
  }
  zVec2DNormalizeNCDRC( &d );
  zVec2DCat( seed, zMax( zVec2DDist( seed, node1 ), zVec2DDist( seed, node2 ) ), &d, node );
}

/* find nodes of a 2D Voronoi cell by visiting triangles around the seed clockwise from a triangle t, the
 * i-th vertex of which is the seed. */
static bool _zVoronoi2DCellFindLoop(zVoronoi2DData *vd, zDelaunayTri2D *t, int i, const zVec2D *inf, double size)
{
  zDelaunayTri2D *a, *t0 = t;
  zVec2D node, next, corner, n, n_next;
  bool is_outer, is_outer_next;

  is_outer = _zVoronoi2DNode( t, inf, size, &node, &n );
  do{
    a = t->adj[i];
    if( !_zVoronoi2DCellAddLoop( vd, t, a, &node ) ) return false;
    is_outer_next = _zVoronoi2DNode( a, inf, size, &next, &n_next );
    if( is_outer && is_outer_next ){
      _zVoronoi2DNodeCorner( vd->seed, &node, &n, &next, &n_next, &corner );
      if( !_zVoronoi2DCellAddLoop( vd, t, a, &corner ) ) return false;
    }
    i = ( _zDelaunayTri2DFindAdj( a, t ) + 1 ) % 3;
    t = a;
    is_outer = is_outer_next;
    _zVec2DCopy( &next, &node );
    _zVec2DCopy( &n_next, &n );
  } while( t != t0 );
  return true;
}

/* convert a list of 2D Delaunay triangles with outer triangles to a list of 2D Voronoi cells */
static bool _zVoronoi2DListFromDelaunayTri2DList(zVoronoi2DList *vl, zVec2DData *data, zDelaunayTri2DList *tl, const zVec2D *inf)
{
  zVec2D *v;
  zVoronoi2DCell *vc;
  zDelaunayTri2D *t;
  zAABox2D bb;
  double size;
  int i;

  zVec2DDataAABB( data, &bb, NULL );
  size = 1.5 * zVec2DDist( &bb.min, &bb.max );
  zVec2DDataRewind( data );
  while( ( v = zVec2DDataFetch( data ) ) ){
    t = _zDelaunayTri2DListFind( tl, v, inf );
    if( ( i = _zDelaunayTri2DFindVert( t, v ) ) < 0 ) continue; /* coincides with another point */
    if( !( vc = _zVoronoi2DListAdd( vl, v ) ) ) return false;
    if( !_zVoronoi2DCellFindLoop( &vc->data, t, i, inf, size ) ) return false;
  }
  return true;
}

/* print a list of 2D Voronoi cells */
void zVoronoi2DListFPrint(FILE *fp, const zVoronoi2DList *vl)
{
  zVoronoi2DCell *vc;
  zVoronoi2DLoopCell *lc;

  zListForEach( vl, vc ){
    zListForEach( &vc->data.loop, lc )
      zVec2DValueNLFPrint( fp, &lc->data.node );
    zVec2DValueNLFPrint( fp, &zListTail(&vc->data.loop)->data.node );
    fprintf( fp, "\n" );
  }
}

/* 2D Voronoi diagram */
bool zVec2DDataVoronoiDiagram(zVec2DData *data, zVoronoi2DList *vl)
{
  zVec2D inf; /* only the pointer is used */
  zDelaunayTri2DList tl;
  bool ret;

  zListInit( vl );
  zVec2DCreate( &inf, 0, 0 );
  if( !_zDelaunay2DTriangulate( &tl, data, &inf ) ) return false;
  if( !( ret = _zVoronoi2DListFromDelaunayTri2DList( vl, data, &tl, &inf ) ) ){
    ZRUNERROR( ZEO_ERR_VORONOI_CONV );
    zVoronoi2DListDestroy( vl );
  }
  zDelaunayTri2DListDestroy( &tl );
  return ret;
}
