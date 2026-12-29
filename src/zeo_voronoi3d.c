/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_voronoi3d - 3D Voronoi diagram.
 */

#include <stddef.h>
#include <zeo/zeo_voronoi3d.h>

/* *** 3D Delaunay tetrahedralization *** */

/* cell of a list of 3D tetrahedra with working memory for Delaunay tetrahedralization */
typedef struct __zDelaunay3DCell{
  zDelaunayTetra3DListCell cell;  /* has to be the first member */
  struct __zDelaunay3DCell *next; /* next cell in a chain */
  int id;                         /* identifier of the last point tested */
  bool is_conflict;               /* true if the tetrahedron is in conflict with the point */
} _zDelaunay3DCell;

/* cell that has a specified 3D tetrahedron */
#define _zDelaunay3DTetraCell(t) ( (_zDelaunay3DCell *)( (char *)(t) - offsetof( zDelaunayTetra3DListCell, data ) ) )

/* vertices of the faces of a 3D tetrahedron in the same order with zTetra3DFace() */
static const int _zeo_delaunay3d_face[4][3] = { { 1, 2, 3 }, { 0, 3, 2 }, { 0, 1, 3 }, { 0, 2, 1 } };

/* the j-th vertex of the i-th face of a 3D tetrahedron for Delaunay tetrahedralization */
#define _zDelaunayTetra3DFaceVert(tetra,i,j) zTetra3DVert( &(tetra)->t, _zeo_delaunay3d_face[i][j] )

/* create a 3D tetrahedron for Delaunay tetrahedralization */
static zDelaunayTetra3D *_zDelaunayTetra3DCreate(zDelaunayTetra3D *t, zVec3D *v0, zVec3D *v1, zVec3D *v2, zVec3D *v3, zDelaunayTetra3D *t0, zDelaunayTetra3D *t1, zDelaunayTetra3D *t2, zDelaunayTetra3D *t3)
{
  zTetra3DCreate( &t->t, v0, v1, v2, v3 );
  t->adj[0] = t0;
  t->adj[1] = t1;
  t->adj[2] = t2;
  t->adj[3] = t3;
  return t;
}

/* find index of the face shared with the specified adjacent 3D tetrahedron for Delaunay tetrahedralization */
static int _zDelaunayTetra3DFindAdj(const zDelaunayTetra3D *t, const zDelaunayTetra3D *at)
{
  int i;

  for( i=0; i<4; i++ )
    if( t->adj[i] == at ) return i;
  return -1; /* not bound */
}

/* find index of a vertex of a 3D tetrahedron for Delaunay tetrahedralization */
static int _zDelaunayTetra3DFindVert(const zDelaunayTetra3D *t, const zVec3D *v)
{
  int i;

  for( i=0; i<4; i++ )
    if( zTetra3DVert(&t->t,i) == v ) return i;
  return -1; /* not a vertex */
}

/* The outside of the convex hull is filled with outer tetrahedra, each of which consists of a face of
 * the convex hull and the vertex at infinity. The latter is identified only by the pointer inf. The
 * orientations of all tetrahedra including outer ones are positive, and all have four adjacent
 * tetrahedra. */

/* orientation of a 3D point with respect to the i-th face of a 3D tetrahedron, which is positive if the
 * point is beyond the face. */
static int _zDelaunayTetra3DFaceOrient(const zDelaunayTetra3D *t, int i, const zVec3D *p)
{
  return zVec3DOrient3D( _zDelaunayTetra3DFaceVert(t,i,0), _zDelaunayTetra3DFaceVert(t,i,1), _zDelaunayTetra3DFaceVert(t,i,2), p );
}

/* check if a 3D point is in conflict with a 3D tetrahedron for Delaunay tetrahedralization, namely, if it is
 * strictly inside of the circumsphere of the tetrahedron. The circumsphere of an outer tetrahedron is
 * the open half space beyond the face of the convex hull and the inside of the circumcircle of the face.
 * The latter is the section of the circumsphere of the tetrahedron adjacent across the face. */
static bool _zDelaunayTetra3DIsConflict(const zDelaunayTetra3D *t, const zVec3D *p, const zVec3D *inf)
{
  int i, o;

  if( ( i = _zDelaunayTetra3DFindVert( t, inf ) ) >= 0 ){
    if( ( o = _zDelaunayTetra3DFaceOrient( t, i, p ) ) != 0 ) return o < 0; /* the face directs inward */
    t = t->adj[i];
  }
  return zVec3DInSphere3D( zTetra3DVert(&t->t,0), zTetra3DVert(&t->t,1), zTetra3DVert(&t->t,2), zTetra3DVert(&t->t,3), p ) > 0;
}

/* find a 3D tetrahedron that includes a specified point for Delaunay tetrahedralization, walking from the
 * head of a list. If the point is outside of the convex hull, an outer tetrahedron beyond the face of
 * which the point is located is found.
 * Since a point on the circumsphere of a tetrahedron is regarded as outside when it is added, the
 * tetrahedralization is equivalent to that of points infinitesimally perturbed, even if more than four points
 * are on a sphere. Hence, the walk does not circulate. */
static zDelaunayTetra3D *_zDelaunayTetra3DListFind(zDelaunayTetra3DList *tl, const zVec3D *p, const zVec3D *inf)
{
  zDelaunayTetra3D *t, *prev = NULL;
  int i;

  t = &zListHead(tl)->data;
  if( ( i = _zDelaunayTetra3DFindVert( t, inf ) ) >= 0 ) t = t->adj[i];
  do{
    for( i=0; i<4; i++ )
      if( t->adj[i] != prev && _zDelaunayTetra3DFaceOrient( t, i, p ) > 0 ){
        prev = t;
        t = t->adj[i];
        break;
      }
  } while( i < 4 && _zDelaunayTetra3DFindVert( t, inf ) < 0 );
  return t;
}

/* add a new 3D tetrahedron to a list for Delaunay tetrahedralization */
static zDelaunayTetra3D *_zDelaunayTetra3DListAdd(zDelaunayTetra3DList *tl)
{
  _zDelaunay3DCell *tc;

  if( !( tc = zAlloc( _zDelaunay3DCell, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  zListInsertHead( tl, &tc->cell );
  return &tc->cell.data;
}

/* print out edges of 3D tetrahedra of a list to the current position of a file (for debug) */
void zDelaunayTetra3DListFPrint(FILE *fp, const zDelaunayTetra3DList *tl)
{
  static const int path[] = { 0, 1, 2, 0, 3, 1, -1, 2, 3, -1 }; /* paths to cover all edges */
  zDelaunayTetra3DListCell *tc;
  int i;

  zListForEach( tl, tc )
    for( i=0; i<10; i++ ){
      if( path[i] < 0 )
        fprintf( fp, "\n" );
      else
        zVec3DValueNLFPrint( fp, zTetra3DVert(&tc->data.t,path[i]) );
    }
}

/* check if three 3D points are collinear. */
static bool _zDelaunay3DIsCollinear(const zVec3D *a, const zVec3D *b, const zVec3D *c)
{
  return zVec3DOrient2D( a, b, c, zX ) == 0 &&
         zVec3DOrient2D( a, b, c, zY ) == 0 &&
         zVec3DOrient2D( a, b, c, zZ ) == 0;
}

/* create the initial 3D tetrahedron from the first four points that are not coplanar, and the outer
 * tetrahedra around it for Delaunay tetrahedralization. */
static bool _zDelaunay3DCreateInitial(zDelaunayTetra3DList *tl, zVec3DData *data, zVec3D *inf)
{
  zVec3D *v[4], *p;
  zDelaunayTetra3D *t[5];
  const int *id;
  int i, o = 0;

  v[0] = v[1] = v[2] = v[3] = NULL;
  zVec3DDataRewind( data );
  while( !v[3] && ( p = zVec3DDataFetch( data ) ) ){
    if( !v[0] ) v[0] = p;
    else
    if( !v[1] ){
      if( !zVec3DMatch( v[0], p ) ) v[1] = p;
    } else
    if( !v[2] ){
      if( !_zDelaunay3DIsCollinear( v[0], v[1], p ) ) v[2] = p;
    } else
    if( ( o = zVec3DOrient3D( v[0], v[1], v[2], p ) ) != 0 ) v[3] = p;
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
  if( !v[3] ){
    ZRUNERROR( ZEO_ERR_CH_DEG3 );
    return false;
  }
  if( o < 0 ) zSwap( zVec3D*, v[2], v[3] );
  for( i=0; i<5; i++ )
    if( !( t[i] = _zDelaunayTetra3DListAdd( tl ) ) ) return false;
  for( i=0; i<4; i++ ){ /* outer tetrahedra */
    id = _zeo_delaunay3d_face[i];
    _zDelaunayTetra3DCreate( t[i], inf, v[id[0]], v[id[2]], v[id[1]], t[4], t[id[0]], t[id[2]], t[id[1]] );
  }
  _zDelaunayTetra3DCreate( t[4], v[0], v[1], v[2], v[3], t[0], t[1], t[2], t[3] );
  return true;
}

/* find a new 3D tetrahedron adjacent to that on the i-th face of a 3D tetrahedron in the cavity across
 * the edge opposite to the vertex ix of the face, rotating in the cavity about the edge. */
static zDelaunayTetra3D *_zDelaunay3DFindNewAdj(zDelaunayTetra3D *t, int i, int ix, int id)
{
  zVec3D *u, *w, *x;
  int j, iy;

  for( j=0; j==i||j==ix; j++ );
  u = zTetra3DVert( &t->t, j );
  w = zTetra3DVert( &t->t, 6-i-ix-j );
  iy = i;
  while( 1 ){ /* cross the face opposite to ix, and leave iy as the vertex opposite to the next face */
    x = zTetra3DVert( &t->t, iy );
    t = t->adj[ix];
    if( _zDelaunay3DTetraCell(t)->id != id ) return t; /* a new tetrahedron */
    ix = _zDelaunayTetra3DFindVert( t, x );
    iy = 6 - ix - _zDelaunayTetra3DFindVert( t, u ) - _zDelaunayTetra3DFindVert( t, w );
  }
}

/* update a list of 3D tetrahedra for Delaunay tetrahedralization
 *
 * Tetrahedra in conflict with the point are replaced by those composed of the point and the faces of
 * the cavity that the former forms. The cavity is star-shaped with respect to the point.
 * The tetrahedra in the cavity are chained by the breadth-first search. The link of them across a face
 * of the cavity is replaced by that to the new tetrahedron on the face, through which the new
 * tetrahedra find each other. id is the identifier of the point, which has to be positive. */
static bool _zDelaunay3DUpdate(zDelaunayTetra3DList *tl, zVec3D *p, const zVec3D *inf, int id)
{
  zDelaunayTetra3D *t, *a, *tn;
  _zDelaunay3DCell *cavity, *tail, *created = NULL, *tc, *ac;
  zVec3D *v;
  int i, j;

  t = _zDelaunayTetra3DListFind( tl, p, inf );
  for( i=0; i<4; i++ ) /* ignore a point that coincides with a vertex */
    if( ( v = zTetra3DVert(&t->t,i) ) != inf && zVec3DMatch( v, p ) ) return true;
  cavity = tail = _zDelaunay3DTetraCell( t );
  cavity->id = id;
  cavity->is_conflict = true;
  cavity->next = NULL;
  for( tc=cavity; tc; tc=tc->next ){
    t = &tc->cell.data;
    for( i=0; i<4; i++ ){
      a = t->adj[i];
      ac = _zDelaunay3DTetraCell( a );
      if( ac->id != id ){
        ac->id = id;
        if( ( ac->is_conflict = _zDelaunayTetra3DIsConflict( a, p, inf ) ) ){
          ac->next = NULL;
          tail = tail->next = ac;
        }
      }
      if( ac->is_conflict ) continue;
      /* a face of the cavity */
      if( !( tn = _zDelaunayTetra3DListAdd( tl ) ) ) return false;
      _zDelaunayTetra3DCreate( tn, p, _zDelaunayTetra3DFaceVert(t,i,0), _zDelaunayTetra3DFaceVert(t,i,1), _zDelaunayTetra3DFaceVert(t,i,2), a, t, NULL, NULL );
      a->adj[_zDelaunayTetra3DFindAdj(a,t)] = tn;
      t->adj[i] = tn;
      ac = _zDelaunay3DTetraCell( tn );
      ac->id = 0;
      ac->next = created;
      created = ac;
    }
  }
  /* bind the new tetrahedra with each other */
  for( tc=created; tc; tc=tc->next ){
    tn = &tc->cell.data;
    t = tn->adj[1]; /* the tetrahedron in the cavity that shares the face */
    i = _zDelaunayTetra3DFindAdj( t, tn );
    for( j=0; j<3; j++ )
      tn->adj[j+1] = _zDelaunay3DFindNewAdj( t, i, _zeo_delaunay3d_face[i][j], id );
  }
  while( ( tc = cavity ) ){
    cavity = tc->next;
    zListPurge( tl, &tc->cell );
    free( tc );
  }
  return true;
}

/* 3D Delaunay tetrahedralization with outer tetrahedra */
static bool _zDelaunay3DTetrahedralize(zDelaunayTetra3DList *tl, zVec3DData *data, zVec3D *inf)
{
  zVec3D *v;
  int id = 0;

  zListInit( tl );
  if( !_zDelaunay3DCreateInitial( tl, data, inf ) ) goto FAILURE;
  zVec3DDataRewind( data );
  while( ( v = zVec3DDataFetch( data ) ) )
    if( !_zDelaunay3DUpdate( tl, v, inf, ++id ) ) goto FAILURE;
  return true;

 FAILURE:
  zDelaunayTetra3DListDestroy( tl );
  return false;
}

/* purge the outer 3D tetrahedra from the list for Delaunay tetrahedralization */
static void _zDelaunay3DPurgeOuter(zDelaunayTetra3DList *tl, const zVec3D *inf)
{
  zDelaunayTetra3DListCell *tc, *tmp;
  zDelaunayTetra3D *a;
  int i;

  zListForEach( tl, tc )
    if( ( i = _zDelaunayTetra3DFindVert( &tc->data, inf ) ) >= 0 ){
      a = tc->data.adj[i]; /* across the face of the convex hull */
      a->adj[_zDelaunayTetra3DFindAdj(a,&tc->data)] = NULL;
      tmp = tc;
      tc = zListCellPrev( tc );
      zListPurge( tl, tmp );
      free( tmp );
    }
}

/* 3D Delaunay tetrahedralization */
bool zVec3DDataDelaunayTetrahedralize(zVec3DData *data, zDelaunayTetra3DList *tl)
{
  zVec3D inf; /* only the pointer is used */

  zVec3DCreate( &inf, 0, 0, 0 );
  if( !_zDelaunay3DTetrahedralize( tl, data, &inf ) ) return false;
  _zDelaunay3DPurgeOuter( tl, &inf );
  return true;
}
