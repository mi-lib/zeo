/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_voronoi3d - 3D Voronoi diagram.
 */

#include <stddef.h>
#include <zeo/zeo_voronoi3d.h>
#include <zeo/zeo_bv3d_aabb.h>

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

/* *** 3D Voronoi diagram *** */

/* destroy a list of 3D Voronoi cells */
void zVoronoi3DListDestroy(zVoronoi3DList *vl)
{
  zVoronoi3DCell *vc;

  while( !zListIsEmpty( vl ) ){
    zListDeleteHead( vl, &vc );
    zPH3DDestroy( &vc->data.cell );
    zFree( vc );
  }
}

/* add a new 3D Voronoi cell to a list */
static zVoronoi3DCell *_zVoronoi3DListAdd(zVoronoi3DList *vl, zVec3D *seed)
{
  zVoronoi3DCell *vc;

  if( !( vc = zAlloc( zVoronoi3DCell, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  vc->data.seed = seed;
  zPH3DInit( &vc->data.cell );
  zListInsertHead( vl, vc );
  return vc;
}

/* A 3D Voronoi cell is formed by cutting a box by the bisectors between the seed and the points
 * connected with it in the Delaunay tetrahedralization. The circumcenters of the tetrahedra are not used,
 * since they are inaccurate for thin tetrahedra. */

/* node of a 3D Voronoi cell */
typedef struct{
  zVec3D pos;   /* position with respect to the seed */
  double d;     /* signed distance from the bisector (positive if the node is cut off) */
  int end[2];   /* both ends of the edge on which the node is created */
  int next;     /* next node on the section */
  int id;       /* identifier after the renumbering */
} _zVoronoi3DNode;

/* working memory to form a 3D Voronoi cell. The faces are loops of identifiers of nodes, which are
 * counterclockwise from the outside and stored in series. */
typedef struct{
  _zVoronoi3DNode *node; /* nodes */
  int node_num, node_capacity;
  int *loop[2];          /* loops of all faces (the present and the next) */
  int loop_capacity;
  int *tail[2];          /* tails of loops of faces (the present and the next) */
  int face_num, face_capacity;
  zVec3D **neighbor;     /* points already used to cut the cell */
  int neighbor_num, neighbor_capacity;
} _zVoronoi3DWS;

/* result of a cut of a 3D Voronoi cell */
typedef enum{
  _ZVORONOI3D_ERROR,    /* failure of memory allocation */
  _ZVORONOI3D_INVALID,  /* the section is not a simple loop, or overlaps with a face */
  _ZVORONOI3D_VANISHED, /* no thickness remains */
  _ZVORONOI3D_OK
} _zVoronoi3DResult;

/* initialize working memory to form a 3D Voronoi cell. */
static void _zVoronoi3DWSInit(_zVoronoi3DWS *ws)
{
  ws->node = NULL;
  ws->loop[0] = ws->loop[1] = ws->tail[0] = ws->tail[1] = NULL;
  ws->neighbor = NULL;
  ws->node_num = ws->face_num = ws->neighbor_num = 0;
  ws->node_capacity = ws->loop_capacity = ws->face_capacity = ws->neighbor_capacity = 0;
}

/* free working memory to form a 3D Voronoi cell. */
static void _zVoronoi3DWSFree(_zVoronoi3DWS *ws)
{
  free( ws->node );
  free( ws->loop[0] );
  free( ws->loop[1] );
  free( ws->tail[0] );
  free( ws->tail[1] );
  free( ws->neighbor );
}

/* expand a buffer in working memory to form a 3D Voronoi cell. */
static void *_zVoronoi3DWSExpand(void *buf, size_t size, int capacity)
{
  void *newbuf;

  if( !( newbuf = realloc( buf, size * capacity ) ) ) ZALLOCERROR();
  return newbuf;
}

/* reserve working memory to form a 3D Voronoi cell. */
static bool _zVoronoi3DWSReserve(_zVoronoi3DWS *ws, int node_num, int loop_size, int face_num)
{
  void *buf;
  int i, capacity;

  if( node_num > ws->node_capacity ){
    capacity = 2 * node_num;
    if( !( buf = _zVoronoi3DWSExpand( ws->node, sizeof(_zVoronoi3DNode), capacity ) ) ) return false;
    ws->node = (_zVoronoi3DNode *)buf;
    ws->node_capacity = capacity;
  }
  if( loop_size > ws->loop_capacity ){
    capacity = 2 * loop_size;
    for( i=0; i<2; i++ ){
      if( !( buf = _zVoronoi3DWSExpand( ws->loop[i], sizeof(int), capacity ) ) ) return false;
      ws->loop[i] = (int *)buf;
    }
    ws->loop_capacity = capacity;
  }
  if( face_num > ws->face_capacity ){
    capacity = 2 * face_num;
    for( i=0; i<2; i++ ){
      if( !( buf = _zVoronoi3DWSExpand( ws->tail[i], sizeof(int), capacity ) ) ) return false;
      ws->tail[i] = (int *)buf;
    }
    ws->face_capacity = capacity;
  }
  return true;
}

/* initialize a 3D Voronoi cell as a box. */
static bool _zVoronoi3DWSSetBox(_zVoronoi3DWS *ws, const zAABox3D *box, const zVec3D *seed)
{
  static const int face[6][4] = {
    { 0, 2, 3, 1 }, { 4, 5, 7, 6 }, { 0, 1, 5, 4 }, { 2, 6, 7, 3 }, { 0, 4, 6, 2 }, { 1, 3, 7, 5 } };
  int i, j;

  if( !_zVoronoi3DWSReserve( ws, 8, 24, 6 ) ) return false;
  for( i=0; i<8; i++ )
    zVec3DCreate( &ws->node[i].pos,
      ( i & 1 ? box->max.c.x : box->min.c.x ) - seed->c.x,
      ( i & 2 ? box->max.c.y : box->min.c.y ) - seed->c.y,
      ( i & 4 ? box->max.c.z : box->min.c.z ) - seed->c.z );
  for( i=0; i<6; i++ ){
    for( j=0; j<4; j++ )
      ws->loop[0][4*i+j] = face[i][j];
    ws->tail[0][i] = 4 * ( i + 1 );
  }
  ws->node_num = 8;
  ws->face_num = 6;
  ws->neighbor_num = 0;
  return true;
}

/* find a node of a 3D Voronoi cell on the section of an edge from a remaining node i to a node j to be
 * cut off. num is the number of nodes before the cut. */
static int _zVoronoi3DWSFindSection(_zVoronoi3DWS *ws, int i, int j, int num)
{
  _zVoronoi3DNode *ni, *nj, *node;
  zVec3D e;
  int k;

  ni = &ws->node[i];
  nj = &ws->node[j];
  if( ni->d == 0 ) return i;
  for( k=num; k<ws->node_num; k++ ) /* already created by the adjacent face */
    if( ws->node[k].end[0] == i && ws->node[k].end[1] == j ) return k;
  node = &ws->node[ws->node_num];
  _zVec3DSub( &nj->pos, &ni->pos, &e );
  zVec3DCat( &ni->pos, ni->d / ( ni->d - nj->d ), &e, &node->pos );
  node->d = 0;
  node->end[0] = i;
  node->end[1] = j;
  node->next = node->id = -1;
  return ws->node_num++;
}

/* renumber nodes of a 3D Voronoi cell, and discard those not used. */
static void _zVoronoi3DWSRenumber(_zVoronoi3DWS *ws)
{
  int i, num, size;

  size = ws->tail[0][ws->face_num-1];
  for( i=0; i<size; i++ )
    ws->node[ws->loop[0][i]].id = 0;
  for( num=0, i=0; i<ws->node_num; i++ )
    if( ws->node[i].id == 0 ){
      ws->node[i].id = num;
      _zVec3DCopy( &ws->node[i].pos, &ws->node[num].pos );
      num++;
    }
  for( i=0; i<size; i++ )
    ws->loop[0][i] = ws->node[ws->loop[0][i]].id;
  ws->node_num = num;
}

/* mark nodes of a 3D Voronoi cell connected with the i-th node on the same side of the bisector. */
static void _zVoronoi3DWSMark(_zVoronoi3DWS *ws, int i)
{
  _zVoronoi3DNode *n0, *n1;
  int j, k, head;
  bool is_marked;

  for( j=0; j<ws->node_num; j++ )
    ws->node[j].id = -1;
  ws->node[i].id = 0;
  do{
    is_marked = false;
    for( head=0, j=0; j<ws->face_num; head=ws->tail[0][j++] )
      for( k=head; k<ws->tail[0][j]; k++ ){
        n0 = &ws->node[ws->loop[0][k]];
        n1 = &ws->node[ws->loop[0][k+1<ws->tail[0][j]?k+1:head]];
        if( ( n0->d > 0 ) == ( n1->d > 0 ) && n0->id != n1->id ){
          n0->id = n1->id = 0;
          is_marked = true;
        }
      }
  } while( is_marked );
}

/* separate nodes of a 3D Voronoi cell into two connected groups, one to remain and the other to be cut
 * off, so that the section is a simple loop. Only nodes about tol from the bisector move to the other
 * group, since the cell is convex except for errors. No nodes are regarded as on the bisector. */
static void _zVoronoi3DWSSeparate(_zVoronoi3DWS *ws, double tol)
{
  int i, imin = 0, imax = 0;

  for( i=0; i<ws->node_num; i++ ){
    if( ws->node[i].d == 0 ) ws->node[i].d = -tol;
    if( ws->node[i].d < ws->node[imin].d ) imin = i;
    if( ws->node[i].d > ws->node[imax].d ) imax = i;
  }
  _zVoronoi3DWSMark( ws, imax );
  for( i=0; i<ws->node_num; i++ )
    if( ws->node[i].d > 0 && ws->node[i].id < 0 ) ws->node[i].d = -tol;
  _zVoronoi3DWSMark( ws, imin );
  for( i=0; i<ws->node_num; i++ )
    if( ws->node[i].d <= 0 && ws->node[i].id < 0 ) ws->node[i].d = tol;
}

/* cut faces of a 3D Voronoi cell by the bisector, and add the section to them. */
static _zVoronoi3DResult _zVoronoi3DWSCutFace(_zVoronoi3DWS *ws)
{
  int i, j, k, n0, n1, head, num, size = 0, size0, face_num = 0, section_num = 0, in, out, crossing, start = -1;
  bool is_on;

  num = ws->node_num;
  for( i=0; i<num; i++ )
    ws->node[i].next = ws->node[i].id = -1;
  /* each face gets at most two new nodes, and the section has at most one node per face. */
  if( !_zVoronoi3DWSReserve( ws, num + 2*ws->face_num, ws->tail[0][ws->face_num-1] + 3*ws->face_num, ws->face_num + 1 ) )
    return _ZVORONOI3D_ERROR;
  for( head=0, i=0; i<ws->face_num; head=ws->tail[0][i++] ){
    size0 = size;
    in = out = -1;
    crossing = 0;
    is_on = true;
    for( j=head; j<ws->tail[0][i]; j++ ){
      n0 = ws->loop[0][j];
      n1 = ws->loop[0][j+1<ws->tail[0][i]?j+1:head];
      if( ws->node[n0].d <= 0 ){
        ws->loop[1][size++] = n0;
        if( ws->node[n0].d < 0 ) is_on = false;
        if( ws->node[n1].d > 0 ){ /* going out */
          if( ++crossing > 1 ) goto INVALID;
          if( ( out = _zVoronoi3DWSFindSection( ws, n0, n1, num ) ) != n0 ) ws->loop[1][size++] = out;
        }
      } else
      if( ws->node[n1].d <= 0 ){ /* coming in */
        if( ( in = _zVoronoi3DWSFindSection( ws, n1, n0, num ) ) != n1 ) ws->loop[1][size++] = in;
      }
    }
    if( in != out ){ /* the section runs oppositely to the face */
      ws->node[start=in].next = out;
      section_num++;
    }
    if( size - size0 >= 3 ){
      if( is_on ) goto INVALID; /* would overlap with the section */
      ws->tail[1][face_num++] = size;
    } else
      size = size0;
  }
  if( section_num < 2 ) goto INVALID;
  for( k=start, i=0; i<section_num; i++ ){
    if( k < 0 || ( i > 0 && k == start ) ) goto INVALID;
    ws->loop[1][size++] = k;
    k = ws->node[k].next;
  }
  if( k != start ) goto INVALID;
  if( section_num >= 3 ) /* otherwise, the section is an edge shared by two faces */
    ws->tail[1][face_num++] = size;
  ws->face_num = face_num;
  zSwap( int*, ws->loop[0], ws->loop[1] );
  zSwap( int*, ws->tail[0], ws->tail[1] );
  _zVoronoi3DWSRenumber( ws );
  return _ZVORONOI3D_OK;

 INVALID:
  ws->node_num = num;
  return _ZVORONOI3D_INVALID;
}

/* cut a 3D Voronoi cell by the bisector between the seed and a point p. Nodes within tol from the bisector
 * are regarded as on it. */
static _zVoronoi3DResult _zVoronoi3DWSCut(_zVoronoi3DWS *ws, const zVec3D *seed, const zVec3D *p, double tol)
{
  _zVoronoi3DResult result;
  zVec3D n;
  double h;
  int i;
  bool is_cut = false, is_left = false;

  _zVec3DSub( p, seed, &n );
  h = 0.5 * zVec3DNormalizeNCDRC( &n ); /* the points might be closer than zTOL. */
  for( i=0; i<ws->node_num; i++ ){
    ws->node[i].d = _zVec3DInnerProd( &ws->node[i].pos, &n ) - h;
    if( zIsTol( ws->node[i].d, tol ) ) ws->node[i].d = 0;
    if( ws->node[i].d > 0 ) is_cut = true;
    if( ws->node[i].d < 0 ) is_left = true;
  }
  if( !is_cut ) return _ZVORONOI3D_OK;
  if( !is_left ) return _ZVORONOI3D_VANISHED;
  if( ( result = _zVoronoi3DWSCutFace( ws ) ) != _ZVORONOI3D_INVALID ) return result;
  _zVoronoi3DWSSeparate( ws, tol );
  return _zVoronoi3DWSCutFace( ws );
}

/* cut a 3D Voronoi cell by the bisector between the seed and a point unless the point is already used. */
static _zVoronoi3DResult _zVoronoi3DWSCutOnce(_zVoronoi3DWS *ws, const zVec3D *seed, zVec3D *p, double tol)
{
  void *buf;
  int i, capacity;

  for( i=0; i<ws->neighbor_num; i++ )
    if( ws->neighbor[i] == p ) return _ZVORONOI3D_OK;
  if( ws->neighbor_num == ws->neighbor_capacity ){
    capacity = 2 * ws->neighbor_capacity + 16;
    if( !( buf = _zVoronoi3DWSExpand( ws->neighbor, sizeof(zVec3D*), capacity ) ) ) return _ZVORONOI3D_ERROR;
    ws->neighbor = (zVec3D **)buf;
    ws->neighbor_capacity = capacity;
  }
  ws->neighbor[ws->neighbor_num++] = p;
  return _zVoronoi3DWSCut( ws, seed, p, tol );
}

/* form a 3D Voronoi cell by visiting tetrahedra around the seed from a tetrahedron t. id is the
 * identifier of the seed, which has to be negative to be distinguished from those for the Delaunay
 * tetrahedralization. */
static _zVoronoi3DResult _zVoronoi3DWSFindCell(_zVoronoi3DWS *ws, const zVec3D *seed, zDelaunayTetra3D *t, const zVec3D *inf, const zAABox3D *box, double tol, int id)
{
  _zDelaunay3DCell *tc, *tail, *ac;
  zVec3D *v;
  _zVoronoi3DResult result;
  int i;

  if( !_zVoronoi3DWSSetBox( ws, box, seed ) ) return _ZVORONOI3D_ERROR;
  tc = tail = _zDelaunay3DTetraCell( t );
  tc->id = id;
  tc->next = NULL;
  for( ; tc; tc=tc->next ){
    t = &tc->cell.data;
    for( i=0; i<4; i++ ){
      if( ( v = zTetra3DVert(&t->t,i) ) == seed ) continue;
      if( v != inf && ( result = _zVoronoi3DWSCutOnce( ws, seed, v, tol ) ) != _ZVORONOI3D_OK ) return result;
      ac = _zDelaunay3DTetraCell( t->adj[i] ); /* shares the seed */
      if( ac->id == id ) continue;
      ac->id = id;
      ac->next = NULL;
      tail = tail->next = ac;
    }
  }
  return _ZVORONOI3D_OK;
}

/* convert a 3D Voronoi cell to a polyhedron. */
static bool _zVoronoi3DWSToPH(const _zVoronoi3DWS *ws, const zVec3D *seed, zPH3D *ph)
{
  const int *loop;
  int i, j, head, k = 0;

  if( !zPH3DAlloc( ph, ws->node_num, ws->tail[0][ws->face_num-1] - 2 * ws->face_num ) ) return false;
  for( i=0; i<ws->node_num; i++ )
    zVec3DAdd( seed, &ws->node[i].pos, zPH3DVert(ph,i) );
  for( head=0, i=0; i<ws->face_num; head=ws->tail[0][i++] ){
    loop = &ws->loop[0][head];
    for( j=2; j<ws->tail[0][i]-head; j++ )
      zTri3DCreate( zPH3DFace(ph,k++), zPH3DVert(ph,loop[0]), zPH3DVert(ph,loop[j-1]), zPH3DVert(ph,loop[j]) );
  }
  return true;
}

/* convert a list of 3D Delaunay tetrahedra with outer tetrahedra to a list of 3D Voronoi cells */
static bool _zVoronoi3DListFromDelaunayTetra3DList(zVoronoi3DList *vl, zVec3DData *data, zDelaunayTetra3DList *tl, const zVec3D *inf)
{
  _zVoronoi3DWS ws;
  _zVoronoi3DResult result;
  zVec3D *v;
  zVoronoi3DCell *vc;
  zDelaunayTetra3D *t;
  zAABox3D box;
  double margin, tol;
  int i, id = 0;
  bool ret = false;

  zVec3DDataAABB( data, &box, NULL );
  margin = 0.5 * zVec3DDist( &box.min, &box.max );
  for( i=0; i<3; i++ ){
    box.min.e[i] -= margin;
    box.max.e[i] += margin;
  }
  tol = zTOL * zVec3DDist( &box.min, &box.max );
  _zVoronoi3DWSInit( &ws );
  zVec3DDataRewind( data );
  while( ( v = zVec3DDataFetch( data ) ) ){
    t = _zDelaunayTetra3DListFind( tl, v, inf );
    if( _zDelaunayTetra3DFindVert( t, v ) < 0 ) continue; /* coincides with another point */
    if( ( result = _zVoronoi3DWSFindCell( &ws, v, t, inf, &box, tol, --id ) ) == _ZVORONOI3D_VANISHED ) continue;
    if( result != _ZVORONOI3D_OK ) goto TERMINATE;
    if( !( vc = _zVoronoi3DListAdd( vl, v ) ) ) goto TERMINATE;
    if( !_zVoronoi3DWSToPH( &ws, v, &vc->data.cell ) ) goto TERMINATE;
  }
  ret = true;
 TERMINATE:
  _zVoronoi3DWSFree( &ws );
  return ret;
}

/* print out edges of the faces of 3D Voronoi cells to the current position of a file (for debug) */
void zVoronoi3DListFPrint(FILE *fp, const zVoronoi3DList *vl)
{
  zVoronoi3DCell *vc;
  const zTri3D *face;
  int i, j;

  zListForEach( vl, vc )
    for( i=0; i<zPH3DFaceNum(&vc->data.cell); i++ ){
      face = zPH3DFace(&vc->data.cell,i);
      for( j=0; j<=3; j++ )
        zVec3DValueNLFPrint( fp, zTri3DVert(face,j%3) );
      fprintf( fp, "\n" );
    }
}

/* 3D Voronoi diagram */
bool zVec3DDataVoronoiDiagram(zVec3DData *data, zVoronoi3DList *vl)
{
  zVec3D inf; /* only the pointer is used */
  zDelaunayTetra3DList tl;
  bool ret;

  zListInit( vl );
  zVec3DCreate( &inf, 0, 0, 0 );
  if( !_zDelaunay3DTetrahedralize( &tl, data, &inf ) ) return false;
  if( !( ret = _zVoronoi3DListFromDelaunayTetra3DList( vl, data, &tl, &inf ) ) ){
    ZRUNERROR( ZEO_ERR_VORONOI_CONV );
    zVoronoi3DListDestroy( vl );
  }
  zDelaunayTetra3DListDestroy( &tl );
  return ret;
}
