/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_cc3d - 3D cell complex.
 */

#include <zeo/zeo_cc3d.h>
#include <zeo/zeo_col.h>

/* Data structure:
 * Each face has two sides. The half-edges on side 0 make a loop counterclockwise about the normal
 * vector of the face, which directs from cell[0] to cell[1], and those on side 1 make the reversed
 * loop. Namely, the half-edges on each side are ordered outward for the cell on that side. The
 * half-edges of a cell make a closed polyhedral surface, in which every half-edge has a twin on
 * the adjacent face. Every half-edge also has a mate on the other side of the same face unless the
 * face is on the boundary of the universe. Hence, the faces around an edge are traversed by
 * alternating twins and mates. A face on the boundary of the universe has the cell inside on side 0
 * and no cell on side 1.
 *
 * Cut of a cell by a plane:
 * It is based on the topology-oriented method (Sugihara et al., 2000). The vertices of the cell are
 * divided into those in front of the plane (V1) and those behind it (V2) so that both V1 and V2 are
 * connected. Then, the edges between V1 and V2 are divided, the faces across them are split, and
 * the cutting face is made by connecting the new vertices. Whatever the numerical values are, the
 * result is combinatorially consistent as far as V1 and V2 are connected.
 * The connectivity is examined on the graph of corners, namely, vertices that have three or more
 * neighbors in the cell, since vertices on edges divided by cuts of neighbor cells are not corners.
 * V1 is found by the breadth-first search from the farthest corner in front of the plane, which is
 * found by hill-climbing. The connectivity of V2 is confirmed by checking that the edges between V1
 * and V2 make a single loop. Hence, the computation is local around V1 in most cases.
 * Vertices on the plane, namely, those made by the cut of an adjacent cell by the same plane and
 * those within the tolerance from the plane, are reused as vertices of the cutting face. They are
 * regarded as behind the plane with the distance exactly zero, so that a duplicate vertex, an edge
 * of length zero and a cell of volume zero are not made. Such a vertex may be followed by two or
 * more vertices in front of the plane; the faces between them are left in front of the plane as
 * they are. If the reuse breaks the consistency in a numerically degenerate case, the vertices are
 * classified again by the distance computed numerically.
 */

/* ********************************************************** */
/* memory management
 * ********************************************************** */

/* accessors of vertices and half-edges. */
#define _zCC3DV(cc,i)     zArrayElemNC(&(cc)->vert,i)
#define _zCC3DHE(cc,i)    zArrayElemNC(&(cc)->he,i)
#define _zCC3DHENum(cc)   zArraySize(&(cc)->he)

/* append a cell to an array, which returns the new cell, or the null pointer if it fails. */
#define _zCC3DArrayPush(array,type,cell) do{ \
  int __n; \
  __n = zArraySize(array); \
  zArrayExpand( array, type, __n+1 ); \
  (cell) = zArraySize(array) == __n+1 ? zArrayElemNC(array,__n) : NULL; \
} while(0)

/* expand the capacities of the full arrays of a cell complex for one more cell, where the sizes
 * are unchanged. It is shared by the arrays, so that the functions to add a cell are inlined. */
#define _zCC3DArrayReserve(array,type) do{ \
  int __n; \
  if( ( __n = zArraySize(array) ) == zArrayCapacity(array) ){ \
    zArrayExpand( array, type, __n+1 ); \
    if( zArraySize(array) != __n+1 ) return false; \
    zArraySetSize( array, __n ); \
  } \
} while(0)
static bool _zCC3DReserve(zCC3D *cc)
{
  _zCC3DArrayReserve( &cc->vert, zCC3DVert );
  _zCC3DArrayReserve( &cc->he,   zCC3DHalfEdge );
  _zCC3DArrayReserve( &cc->face, zCC3DFace );
  _zCC3DArrayReserve( &cc->cell, zCC3DCell );
  return true;
}

/* append a cell to an array of a cell complex, which is frequently used. */
#define _zCC3DPush(cc,array,cell) do{ \
  if( zArraySize(array) == zArrayCapacity(array) && !_zCC3DReserve( cc ) ){ \
    (cell) = NULL; \
    break; \
  } \
  zArraySetSize( array, zArraySize(array)+1 ); \
  (cell) = zArrayHead(array); \
} while(0)

/* push an integer to an array, which is a macro to be expanded inline in frequent uses, where the
 * array and the value are evaluated more than once. The expansion of the array is separated, so that
 * the code expanded inline is small. */
static bool _zCC3DIndexPushExpand(zIndexStruct *v, int val)
{
  int *p;

  _zCC3DArrayPush( v, int, p );
  if( !p ) return false;
  *p = val;
  return true;
}
#define _zCC3DIndexPush(v,val) ( zArraySize(v) < zArrayCapacity(v) ? \
  ( zIndexSetElemNC( v, zArraySize(v), val ), zArraySetSize( v, zArraySize(v)+1 ), true ) : \
  _zCC3DIndexPushExpand( v, val ) )

/* workspaces in a cell complex */
enum{
  _ZEO_CC3D_WS_V1 = 0,
  _ZEO_CC3D_WS_IN,
  _ZEO_CC3D_WS_LOOP,
  _ZEO_CC3D_WS_BUF,
  _ZEO_CC3D_WS_X,
  _ZEO_CC3D_WS_K0,
  _ZEO_CC3D_WS_K1,
  _ZEO_CC3D_WS_QUEUE,
};

/* a workspace, which is emptied. */
static zIndexStruct *_zCC3DWS(zCC3D *cc, int i)
{
  zArraySetSize( &cc->_ws[i], 0 );
  return &cc->_ws[i];
}

/* add a vertex. */
static int _zCC3DAddVert(zCC3D *cc, const zVec3D *p)
{
  zCC3DVert *v;

  _zCC3DPush( cc, &cc->vert, v );
  if( !v ) return -1;
  zVec3DCopy( p, &v->p );
  v->_stamp = v->_visit = v->_on = 0;
  v->_side = 0;
  return zCC3DVertNum(cc) - 1;
}

/* add a half-edge. */
static int _zCC3DAddHalfEdge(zCC3D *cc, int org, int face, int side)
{
  zCC3DHalfEdge *h;

  _zCC3DPush( cc, &cc->he, h );
  if( !h ) return -1;
  h->org = org;
  h->next = h->prev = h->twin = h->mate = -1;
  h->face = face;
  h->side = side;
  h->_aux = 0;
  return _zCC3DHENum(cc) - 1;
}

/* add a face. */
static int _zCC3DAddFace(zCC3D *cc, int cell0, int cell1, int tag)
{
  zCC3DFace *f;

  _zCC3DPush( cc, &cc->face, f );
  if( !f ) return -1;
  f->cell[0] = cell0;
  f->cell[1] = cell1;
  f->he[0] = f->he[1] = -1;
  f->tag = tag;
  return zCC3DFaceNum(cc) - 1;
}

/* add a cell. */
static int _zCC3DAddCell(zCC3D *cc, bool solid)
{
  zCC3DCell *c;

  _zCC3DPush( cc, &cc->cell, c );
  if( !c ) return -1;
  c->he = -1;
  c->solid = solid;
  zAABox3DInit( &c->aabb );
  c->_cand = false;
  return zCC3DCellNum(cc) - 1;
}

/* initialize a 3D cell complex. */
zCC3D *zCC3DInit(zCC3D *cc)
{
  int i;

  zAABox3DInit( &cc->universe );
  cc->tol = 0;
  zArrayInit( &cc->vert );
  zArrayInit( &cc->he );
  zArrayInit( &cc->face );
  zArrayInit( &cc->cell );
  cc->_stamp = 0;
  cc->_tag = 0;
  cc->_plane = 0;
  cc->_useon = true;
  for( i=0; i<8; i++ ) cc->_corner[i] = -1;
  for( i=0; i<_ZEO_CC3D_WS_NUM; i++ ) zArrayInit( &cc->_ws[i] );
  return cc;
}

/* destroy a 3D cell complex. */
void zCC3DDestroy(zCC3D *cc)
{
  int i;

  for( i=0; i<_ZEO_CC3D_WS_NUM; i++ ) zArrayFree( &cc->_ws[i] );
  zArrayFree( &cc->vert );
  zArrayFree( &cc->he );
  zArrayFree( &cc->face );
  zArrayFree( &cc->cell );
  zCC3DInit( cc );
}

/* set the universe of a 3D cell complex and the tolerance proportional to its scale. */
static void _zCC3DSetUniverse(zCC3D *cc, const zAABox3D *universe)
{
  double scale;
  int k;

  zCopy( zAABox3D, universe, &cc->universe );
  for( scale=0, k=0; k<3; k++ ){
    scale = zMax( scale, fabs( universe->min.e[k] ) );
    scale = zMax( scale, fabs( universe->max.e[k] ) );
    scale = zMax( scale, universe->max.e[k] - universe->min.e[k] );
  }
  cc->tol = zTOL * scale;
}

/* create a 3D cell complex of the universe. */
zCC3D *zCC3DCreate(zCC3D *cc, const zAABox3D *universe)
{
  /* vertex i is at (i&1 ? xmax : xmin, i&2 ? ymax : ymin, i&4 ? zmax : zmin) */
  static const int facevert[6][4] = {
    { 0, 4, 6, 2 }, { 1, 3, 7, 5 }, { 0, 1, 5, 4 }, { 2, 6, 7, 3 }, { 0, 2, 3, 1 }, { 4, 5, 7, 6 },
  };
  zVec3D p;
  int i, j, k, h;

  zCC3DInit( cc );
  if( !( universe->min.c.x < universe->max.c.x && universe->min.c.y < universe->max.c.y && universe->min.c.z < universe->max.c.z ) ){
    ZRUNERROR( ZEO_ERR_ELEM_DEG_BOX );
    return NULL;
  }
  _zCC3DSetUniverse( cc, universe );
  for( i=0; i<8; i++ ){
    zVec3DCreate( &p, i & 1 ? universe->max.c.x : universe->min.c.x,
                      i & 2 ? universe->max.c.y : universe->min.c.y,
                      i & 4 ? universe->max.c.z : universe->min.c.z );
    if( _zCC3DAddVert( cc, &p ) < 0 ) goto FAILURE;
  }
  if( _zCC3DAddCell( cc, false ) < 0 ) goto FAILURE;
  zCopy( zAABox3D, universe, &zCC3DCell(cc,0)->aabb );
  for( i=0; i<6; i++ ){
    if( _zCC3DAddFace( cc, 0, -1, 0 ) < 0 ) goto FAILURE;
    for( j=0; j<4; j++ )
      if( _zCC3DAddHalfEdge( cc, facevert[i][j], i, 0 ) < 0 ) goto FAILURE;
    for( j=0; j<4; j++ ){
      h = 4*i + j;
      _zCC3DHE(cc,h)->next = 4*i + (j+1)%4;
      _zCC3DHE(cc,h)->prev = 4*i + (j+3)%4;
    }
    zCC3DFace(cc,i)->he[0] = 4*i;
  }
  for( h=0; h<24; h++ ) /* twins */
    for( k=0; k<24; k++ )
      if( _zCC3DHE(cc,k)->org == _zCC3DHE(cc,_zCC3DHE(cc,h)->next)->org && _zCC3DHE(cc,_zCC3DHE(cc,k)->next)->org == _zCC3DHE(cc,h)->org ){
        _zCC3DHE(cc,h)->twin = k;
        break;
      }
  zCC3DCell(cc,0)->he = 0;
  for( i=0; i<8; i++ ) cc->_corner[i] = i;
  return cc;

 FAILURE:
  zCC3DDestroy( cc );
  return NULL;
}

/* ********************************************************** */
/* cut of a cell by a plane
 * ********************************************************** */

#define _zCC3DTarget(cc,h)   _zCC3DHE(cc,_zCC3DHE(cc,h)->next)->org
/* connect half-edges a and b as a->next = b, b->prev = a. */
#define _zCC3DLink(cc,a,b)    do{ _zCC3DHE(cc,a)->next = (b); _zCC3DHE(cc,b)->prev = (a); } while(0)
/* pair half-edges a and b as twins / mates. */
#define _zCC3DSetTwin(cc,a,b) do{ _zCC3DHE(cc,a)->twin = (b); _zCC3DHE(cc,b)->twin = (a); } while(0)
#define _zCC3DSetMate(cc,a,b) do{ _zCC3DHE(cc,a)->mate = (b); _zCC3DHE(cc,b)->mate = (a); } while(0)
#define _zCC3DRotate(cc,h)   _zCC3DHE(cc,_zCC3DHE(cc,h)->prev)->twin /* next outgoing half-edge around the origin */

/* check if a vertex is regarded as on the current cutting plane. */
#define _zCC3DIsOn(cc,v) ( (cc)->_useon && _zCC3DV(cc,v)->_on == (cc)->_plane )

/* signed distance of a vertex from a plane. A vertex within the tolerance is marked as on the plane. */
static double _zCC3DDist(zCC3D *cc, int v, const zPlane3D *plane)
{
  zVec3D d;

  double s;

  if( _zCC3DIsOn( cc, v ) ) return 0;
  zVec3DSub( &_zCC3DV(cc,v)->p, zPlane3DOrg(plane), &d );
  s = zVec3DInnerProd( &d, zPlane3DNorm(plane) );
  if( cc->_useon && fabs( s ) <= cc->tol ){ /* regarded as on the plane */
    _zCC3DV(cc,v)->_on = cc->_plane;
    return 0;
  }
  return s;
}

/* check if the origin of a half-edge is a corner, namely, has three or more neighbors. */
static bool _zCC3DIsCorner(zCC3D *cc, int h)
{
  int g, n = 0;

  g = h;
  do{
    if( ++n >= 3 ) return true;
    g = _zCC3DRotate( cc, g );
  } while( g != h );
  return false;
}

/* the last half-edge of a chain from a corner, which ends at a corner. */
static int _zCC3DChainEnd(zCC3D *cc, int h)
{
  while( !_zCC3DIsCorner( cc, _zCC3DHE(cc,h)->next ) ) h = _zCC3DHE(cc,h)->next;
  return h;
}

/* find a half-edge whose origin is the farthest (sign=1) or the nearest (sign=-1) vertex of a cell
 * from a plane by hill-climbing. Since the cell is convex, a vertex none of whose neighbors is
 * farther is the farthest. Vertices at the same distance within the tolerance, which lie on a face
 * or an edge parallel to the plane or on tiny edges made by numerical errors, are searched
 * breadth-first to find a farther neighbor. If it stops without reaching the side of the plane to
 * climb to, all vertices are searched, since a cluster of almost identical vertices might be larger
 * than the margin and trap it. */
static int _zCC3DClimb(zCC3D *cc, int h, const zPlane3D *plane, double sign, double *s, zIndexStruct *queue)
{
  int i, g, hp, best, w;
  double sv, sw, sb, margin = 2*cc->tol;

  cc->_stamp++;
  _zCC3DV(cc,_zCC3DHE(cc,h)->org)->_visit = cc->_stamp;
  sv = sign * _zCC3DDist( cc, _zCC3DHE(cc,h)->org, plane );
  zArraySetSize( queue, 0 );
  if( !_zCC3DIndexPush( queue, h ) ) return -1;
  for( i=0; i<zArraySize(queue); i++ ){
    hp = zIndexElemNC(queue,i);
    best = -1;
    sb = sv;
    g = hp;
    do{
      if( ( sw = sign * _zCC3DDist( cc, _zCC3DTarget( cc, g ), plane ) ) > sb ){
        sb = sw;
        best = g;
      }
      g = _zCC3DRotate( cc, g );
    } while( g != hp );
    if( best >= 0 ){ /* climb up, which never makes a loop since the distance strictly increases */
      h = _zCC3DHE(cc,best)->next;
      _zCC3DV(cc,_zCC3DHE(cc,h)->org)->_visit = ++cc->_stamp; /* plateau is searched again at the new level */
      sv = sb;
      zArraySetSize( queue, 0 );
      if( !_zCC3DIndexPush( queue, h ) ) return -1;
      i = -1;
      continue;
    }
    /* plateau including tiny edges made by numerical errors. The margin is twice the tolerance,
     * since a vertex regarded as on a plane is up to tol away from it, and its distance is taken as 0. */
    g = hp;
    do{
      w = _zCC3DTarget( cc, g );
      if( _zCC3DV(cc,w)->_visit != cc->_stamp && sign * _zCC3DDist( cc, w, plane ) >= sv - margin ){
        _zCC3DV(cc,w)->_visit = cc->_stamp;
        if( !_zCC3DIndexPush( queue, _zCC3DHE(cc,g)->next ) ) return -1;
      }
      g = _zCC3DRotate( cc, g );
    } while( g != hp );
    if( i == zArraySize(queue) - 1 && sv <= cc->tol && margin < HUGE_VAL ){
      margin = HUGE_VAL; /* search all vertices */
      i = -1;
    }
  }
  *s = sign * sv;
  return h;
}

/* move from a vertex to the corner of the chain on which it lies with the farther (sign=1) or
 * nearer (sign=-1) distance from a plane. */
static int _zCC3DToCorner(zCC3D *cc, int h, const zPlane3D *plane, double sign, double *s)
{
  int h1, h2;
  double s1, s2;

  if( _zCC3DIsCorner( cc, h ) ){
    *s = _zCC3DDist( cc, _zCC3DHE(cc,h)->org, plane );
    return h;
  }
  h1 = _zCC3DHE(cc,_zCC3DChainEnd( cc, h ))->next;
  h2 = _zCC3DHE(cc,_zCC3DChainEnd( cc, _zCC3DRotate( cc, h ) ))->next;
  s1 = _zCC3DDist( cc, _zCC3DHE(cc,h1)->org, plane );
  s2 = _zCC3DDist( cc, _zCC3DHE(cc,h2)->org, plane );
  if( sign * s1 >= sign * s2 ){
    *s = s1;
    return h1;
  }
  *s = s2;
  return h2;
}

/* workspace for a cut. */
typedef struct{
  int stamp;          /* stamp of V1 */
  zIndexStruct *v1;   /* outgoing half-edges of corners in V1 */
  zIndexStruct *in;   /* half-edges entering V1 from V2 */
  zIndexStruct *loop; /* half-edges entering V1 in the order of the loop */
  zIndexStruct *buf;  /* buffer */
} _zCC3DCutWS;

static void _zCC3DCutWSInit(zCC3D *cc, _zCC3DCutWS *ws)
{
  ws->stamp = 0;
  ws->v1   = _zCC3DWS( cc, _ZEO_CC3D_WS_V1 );
  ws->in   = _zCC3DWS( cc, _ZEO_CC3D_WS_IN );
  ws->loop = _zCC3DWS( cc, _ZEO_CC3D_WS_LOOP );
  ws->buf  = _zCC3DWS( cc, _ZEO_CC3D_WS_BUF );
}

#define _zCC3DIsV1(cc,ws,v) ( _zCC3DV(cc,v)->_stamp == (ws)->stamp && _zCC3DV(cc,v)->_side == 1 )
#define _zCC3DSetV1(cc,ws,v) do{ _zCC3DV(cc,v)->_stamp = (ws)->stamp; _zCC3DV(cc,v)->_side = 1; } while(0)

/* find corners in V1 connected to a corner by the breadth-first search. */
static bool _zCC3DFindV1(zCC3D *cc, _zCC3DCutWS *ws, int h, const zPlane3D *plane)
{
  int i, g, e, b;

  _zCC3DSetV1( cc, ws, _zCC3DHE(cc,h)->org );
  if( !_zCC3DIndexPush( ws->v1, h ) ) return false;
  for( i=0; i<zArraySize(ws->v1); i++ ){
    g = h = zIndexElemNC(ws->v1,i);
    do{
      e = _zCC3DChainEnd( cc, g );
      b = _zCC3DTarget( cc, e );
      if( !_zCC3DIsV1( cc, ws, b ) && _zCC3DDist( cc, b, plane ) > cc->tol ){
        _zCC3DSetV1( cc, ws, b );
        if( !_zCC3DIndexPush( ws->v1, _zCC3DHE(cc,e)->next ) ) return false;
      }
      g = _zCC3DRotate( cc, g );
    } while( g != h );
  }
  return true;
}

/* classify vertices on chains from corners in V1, and find half-edges entering V1 from V2. */
static bool _zCC3DFindBoundary(zCC3D *cc, _zCC3DCutWS *ws, const zPlane3D *plane)
{
  int i, j, k, g, h, b;

  zArraySetSize( ws->in, 0 );
  for( i=0; i<zArraySize(ws->v1); i++ ){
    g = h = zIndexElemNC(ws->v1,i);
    do{
      /* half-edges on the chain */
      zArraySize(zArrayBuf(ws)) = 0;
      for( k=g; ; k=_zCC3DHE(cc,k)->next ){
        if( !_zCC3DIndexPush( zArrayBuf(ws), k ) ) return false;
        if( _zCC3DIsCorner( cc, _zCC3DHE(cc,k)->next ) ) break;
      }
      b = _zCC3DTarget( cc, k );
      if( _zCC3DIsV1( cc, ws, b ) ){
        for( j=0; j<zArraySize(zArrayBuf(ws))-1; j++ ) _zCC3DSetV1( cc, ws, _zCC3DTarget( cc, zIndexElemNC(ws->buf,j) ) );
      } else{
        /* the chain crosses the plane at the first vertex in front of it from V2 */
        for( k=zArraySize(zArrayBuf(ws))-1; k>0; k-- )
          if( _zCC3DDist( cc, _zCC3DHE(cc,zIndexElemNC(ws->buf,k))->org, plane ) > 0 ) break;
        for( j=0; j<k; j++ ) _zCC3DSetV1( cc, ws, _zCC3DTarget( cc, zIndexElemNC(ws->buf,j) ) );
        if( !_zCC3DIndexPush( ws->in, _zCC3DHE(cc,zIndexElemNC(ws->buf,k))->twin ) ) return false;
      }
      g = _zCC3DRotate( cc, g );
    } while( g != h );
  }
  return true;
}

/* the next half-edge entering V1 on the loop of the boundary between V1 and V2. */
static int _zCC3DNextEntering(zCC3D *cc, _zCC3DCutWS *ws, int e)
{
  int f;

  for( f=_zCC3DHE(cc,e)->next; _zCC3DIsV1( cc, ws, _zCC3DTarget( cc, f ) ); f=_zCC3DHE(cc,f)->next );
  return _zCC3DHE(cc,f)->twin;
}

/* trace the loop of the boundary between V1 and V2. */
static bool _zCC3DTraceLoop(zCC3D *cc, _zCC3DCutWS *ws, bool *single)
{
  int i, e, stamp;

  *single = false;
  stamp = ++cc->_stamp;
  for( i=0; i<zArraySize(ws->in); i++ ) _zCC3DHE(cc,zIndexElemNC(ws->in,i))->_aux = stamp;
  zArraySetSize( ws->loop, 0 );
  if( zArraySize(ws->in) < 3 ) return true;
  e = zIndexElemNC(ws->in,0);
  do{
    if( _zCC3DHE(cc,e)->_aux != stamp || zArraySize(ws->loop) >= zArraySize(ws->in) ) return true;
    if( !_zCC3DIndexPush( ws->loop, e ) ) return false;
    e = _zCC3DNextEntering( cc, ws, e );
  } while( e != zIndexElemNC(ws->in,0) );
  *single = zArraySize(ws->loop) == zArraySize(ws->in);
  return true;
}

/* make V2 connected by moving corners not connected to the nearest corner into V1. This is
 * required only in numerically inconsistent cases. */
static bool _zCC3DMakeV2Connected(zCC3D *cc, _zCC3DCutWS *ws, int hmin)
{
  zIndexStruct *queue;
  int i, g, h, e, b, visit;
  bool ret = false;

  queue = _zCC3DWS( cc, _ZEO_CC3D_WS_QUEUE );
  /* corners in V2 connected to the nearest corner */
  visit = ++cc->_stamp;
  _zCC3DV(cc,_zCC3DHE(cc,hmin)->org)->_visit = visit;
  if( !_zCC3DIndexPush( queue, hmin ) ) goto TERMINATE;
  for( i=0; i<zArraySize(queue); i++ ){
    g = h = zIndexElemNC(queue,i);
    do{
      e = _zCC3DChainEnd( cc, g );
      b = _zCC3DTarget( cc, e );
      if( !_zCC3DIsV1( cc, ws, b ) && _zCC3DV(cc,b)->_visit != visit ){
        _zCC3DV(cc,b)->_visit = visit;
        if( !_zCC3DIndexPush( queue, _zCC3DHE(cc,e)->next ) ) goto TERMINATE;
      }
      g = _zCC3DRotate( cc, g );
    } while( g != h );
  }
  /* the other corners are moved to V1 */
  zArraySetSize( queue, 0 );
  if( !_zCC3DIndexPush( queue, hmin ) ) goto TERMINATE;
  visit = ++cc->_stamp; /* visit of half-edges */
  _zCC3DHE(cc,hmin)->_aux = visit;
  for( i=0; i<zArraySize(queue); i++ ){
    h = zIndexElemNC(queue,i);
    if( !_zCC3DIsV1( cc, ws, _zCC3DHE(cc,h)->org ) && _zCC3DV(cc,_zCC3DHE(cc,h)->org)->_visit != visit - 1 &&
        _zCC3DIsCorner( cc, h ) ){
      _zCC3DSetV1( cc, ws, _zCC3DHE(cc,h)->org );
      if( !_zCC3DIndexPush( ws->v1, h ) ) goto TERMINATE;
    }
    g = _zCC3DHE(cc,h)->next;
    if( _zCC3DHE(cc,g)->_aux != visit ){
      _zCC3DHE(cc,g)->_aux = visit;
      if( !_zCC3DIndexPush( queue, g ) ) goto TERMINATE;
    }
    g = _zCC3DHE(cc,h)->twin;
    if( _zCC3DHE(cc,g)->_aux != visit ){
      _zCC3DHE(cc,g)->_aux = visit;
      if( !_zCC3DIndexPush( queue, g ) ) goto TERMINATE;
    }
  }
  ret = true;
 TERMINATE:
  return ret;
}

/* divide an edge by a vertex on all faces around the edge. */
static bool _zCC3DSplitEdge(zCC3D *cc, int e, int x, zIndexStruct *s)
{
  int i, h, t, n, tw, mt;

  /* half-edges around the edge */
  zArraySetSize( s, 0 );
  for( h=e; ; ){
    t = _zCC3DHE(cc,h)->twin;
    if( !_zCC3DIndexPush( s, h ) || !_zCC3DIndexPush( s, t ) ) return false;
    if( ( h = _zCC3DHE(cc,t)->mate ) < 0 || h == e ) break;
  }
  if( h < 0 )
    for( h=_zCC3DHE(cc,e)->mate; h>=0; h=_zCC3DHE(cc,t)->mate ){
      t = _zCC3DHE(cc,h)->twin;
      if( !_zCC3DIndexPush( s, h ) || !_zCC3DIndexPush( s, t ) ) return false;
    }
  /* divide half-edges */
  n = zArraySize(s);
  for( i=0; i<n; i++ ){
    h = zIndexElemNC(s,i);
    if( ( t = _zCC3DAddHalfEdge( cc, x, _zCC3DHE(cc,h)->face, _zCC3DHE(cc,h)->side ) ) < 0 ) return false;
    _zCC3DHE(cc,t)->next = _zCC3DHE(cc,h)->next;
    _zCC3DHE(cc,t)->prev = h;
    _zCC3DHE(cc,_zCC3DHE(cc,h)->next)->prev = t;
    _zCC3DHE(cc,h)->next = t;
    _zCC3DHE(cc,t)->twin = _zCC3DHE(cc,h)->twin; /* old twin and mate temporarily */
    _zCC3DHE(cc,t)->mate = _zCC3DHE(cc,h)->mate;
    _zCC3DHE(cc,h)->_aux = t;
  }
  for( i=0; i<n; i++ ){
    h = zIndexElemNC(s,i);
    t = _zCC3DHE(cc,h)->next;
    tw = _zCC3DHE(cc,t)->twin;
    mt = _zCC3DHE(cc,t)->mate;
    _zCC3DHE(cc,h)->twin = _zCC3DHE(cc,tw)->_aux;
    _zCC3DHE(cc,t)->twin = tw;
    if( mt >= 0 ){
      _zCC3DHE(cc,h)->mate = _zCC3DHE(cc,mt)->_aux;
      _zCC3DHE(cc,t)->mate = mt;
    }
  }
  for( i=0; i<n; i++ ) _zCC3DHE(cc,zIndexElemNC(s,i))->_aux = 0; /* not to be confused with stamps */
  return true;
}

/* update the cell of faces and the bounding box of a cell by traversing its half-edges. */
static bool _zCC3DUpdateCell(zCC3D *cc, int c)
{
  zIndexStruct *queue;
  zCC3DHalfEdge *h;
  zVec3D *p;
  int i, g, visit;
  bool ret = false;

  queue = _zCC3DWS( cc, _ZEO_CC3D_WS_QUEUE );
  visit = ++cc->_stamp;
  _zCC3DHE(cc,zCC3DCell(cc,c)->he)->_aux = visit;
  if( !_zCC3DIndexPush( queue, zCC3DCell(cc,c)->he ) ) goto TERMINATE;
  p = &_zCC3DV(cc,_zCC3DHE(cc,zCC3DCell(cc,c)->he)->org)->p;
  zVec3DCopy( p, &zCC3DCell(cc,c)->aabb.min );
  zVec3DCopy( p, &zCC3DCell(cc,c)->aabb.max );
  for( i=0; i<zArraySize(queue); i++ ){
    h = _zCC3DHE(cc,zIndexElemNC(queue,i));
    zCC3DFace(cc,h->face)->cell[h->side] = c;
    zAABox3DEnlarge( &zCC3DCell(cc,c)->aabb, &_zCC3DV(cc,h->org)->p );
    g = h->next;
    if( _zCC3DHE(cc,g)->_aux != visit ){
      _zCC3DHE(cc,g)->_aux = visit;
      if( !_zCC3DIndexPush( queue, g ) ) goto TERMINATE;
    }
    g = _zCC3DHE(cc,zIndexElemNC(queue,i))->twin;
    if( _zCC3DHE(cc,g)->_aux != visit ){
      _zCC3DHE(cc,g)->_aux = visit;
      if( !_zCC3DIndexPush( queue, g ) ) goto TERMINATE;
    }
  }
  ret = true;
 TERMINATE:
  return ret;
}

/* check if an entry of the loop and the next share a vertex on the cutting plane. */
static bool _zCC3DLoopIsDup(zCC3D *cc, _zCC3DCutWS *ws, int i)
{
  int u;

  u = _zCC3DHE(cc,zIndexElemNC(ws->loop,i))->org;
  return _zCC3DIsOn( cc, u ) && u == _zCC3DHE(cc,zIndexElemNC(ws->loop,(i+1)%zArraySize(ws->loop)))->org;
}

/* check if vertices on the cutting plane can be reused as vertices of the cutting face. The
 * entries of the loop from such a vertex have to be consecutive, the cutting face has to have three
 * or more vertices, and a face across an edge between two such vertices, which is an edge of the
 * cutting face, must be behind the plane. */
static bool _zCC3DCheckReuse(zCC3D *cc, _zCC3DCutWS *ws)
{
  int i, i0, k, m, n, u, h, g, visit;

  n = zArraySize(ws->loop);
  for( i0=0; i0<n && _zCC3DLoopIsDup( cc, ws, (i0+n-1)%n ); i0++ );
  if( i0 == n ) return false;
  visit = ++cc->_stamp;
  for( m=0, k=0; k<n; k++ ){
    i = ( i0 + k ) % n;
    if( !_zCC3DLoopIsDup( cc, ws, i ) ) m++;
    if( !_zCC3DIsOn( cc, ( u = _zCC3DHE(cc,zIndexElemNC(ws->loop,i))->org ) ) ) continue;
    if( k > 0 && _zCC3DLoopIsDup( cc, ws, (i+n-1)%n ) ) continue; /* in a run of the vertex */
    if( _zCC3DV(cc,u)->_visit == visit ) return false;
    _zCC3DV(cc,u)->_visit = visit;
  }
  if( m < 3 ) return false;
  for( i=0; i<n; i++ ){
    if( !_zCC3DIsOn( cc, _zCC3DHE(cc,zIndexElemNC(ws->loop,i))->org ) ||
        !_zCC3DIsOn( cc, _zCC3DHE(cc,zIndexElemNC(ws->loop,(i+1)%n))->org ) ||
        _zCC3DLoopIsDup( cc, ws, i ) ) continue;
    h = _zCC3DHE(cc,zIndexElemNC(ws->loop,i))->prev;
    if( _zCC3DHE(cc,_zCC3DHE(cc,zIndexElemNC(ws->loop,(i+1)%n))->twin)->next != h ) continue;
    g = _zCC3DHE(cc,h)->twin;
    do{
      if( _zCC3DIsV1( cc, ws, _zCC3DHE(cc,g)->org ) ) return false;
      g = _zCC3DHE(cc,g)->next;
    } while( g != _zCC3DHE(cc,h)->twin );
  }
  return true;
}

/* vertices of the cutting face on the edges of the loop entering V1, which are put into x.
 * A vertex behind the plane on an edge entering V1 is reused as a vertex of the cutting face if it
 * was made on the same plane by a cut of a neighbor cell. Otherwise, the edge is divided. */
static bool _zCC3DSplitCellVert(zCC3D *cc, _zCC3DCutWS *ws, const zPlane3D *plane, zIndexStruct *x)
{
  zVec3D p;
  double su, sw, t;
  int i, j, e, u, w;

  for( i=0; i<zArraySize(ws->loop); i++ ){
    e = zIndexElemNC(ws->loop,i);
    u = _zCC3DHE(cc,e)->org;
    if( _zCC3DIsOn( cc, u ) ){ /* reuse */
      if( !_zCC3DIndexPush( x, u ) ) return false;
      continue;
    }
    w = _zCC3DTarget( cc, e );
    su = _zCC3DDist( cc, u, plane );
    sw = _zCC3DDist( cc, w, plane );
    t = sw > su ? zLimit( -su / ( sw - su ), 0, 1 ) : 0.5;
    /* the coordinate shared by both ends is exactly kept, so that vertices on the boundary of the
     * universe are exactly on it */
    _zVec3DInterDiv( &_zCC3DV(cc,u)->p, &_zCC3DV(cc,w)->p, t, &p );
    if( ( j = _zCC3DAddVert( cc, &p ) ) < 0 || !_zCC3DIndexPush( x, j ) ||
        !_zCC3DSplitEdge( cc, e, j, zArrayBuf(ws) ) ) return false;
    _zCC3DV(cc,j)->_on = cc->_plane;
  }
  return true;
}

/* a new cell in front of the plane and the cutting face between the cell c and it. The half-edges
 * of the cutting face on the sides 0 and 1 are put into k0 and k1, respectively, which correspond to
 * the entries of the loop in ws->in. An entry followed by the same reused vertex is skipped, since the
 * face across it is entirely in front of the plane except the vertex. It returns the new cell. */
static int _zCC3DSplitCellCap(zCC3D *cc, int c, _zCC3DCutWS *ws, const zIndexStruct *x, zIndexStruct *k0, zIndexStruct *k1, int tag)
{
  int n, ne, i, j, l, cf, cap;

  n = zArraySize(ws->loop);
  zArraySetSize( ws->in, 0 );
  for( i=0; i<n; i++ )
    if( zIndexElemNC(x,i) != zIndexElemNC(x,(i+1)%n) && !_zCC3DIndexPush( ws->in, i ) ) return -1;
  ne = zArraySize(ws->in);
  if( ( cf = _zCC3DAddCell( cc, zCC3DCell(cc,c)->solid ) ) < 0 ||
      ( cap = _zCC3DAddFace( cc, c, cf, tag ) ) < 0 ) return -1;
  for( l=0; l<ne; l++ ){
    i = zIndexElemNC(ws->in,l);
    if( ( j = _zCC3DAddHalfEdge( cc, zIndexElemNC(x,(i+1)%n), cap, 0 ) ) < 0 || !_zCC3DIndexPush( k0, j ) ||
        ( j = _zCC3DAddHalfEdge( cc, zIndexElemNC(x,i), cap, 1 ) ) < 0 || !_zCC3DIndexPush( k1, j ) ) return -1;
  }
  for( l=0; l<ne; l++ ){
    /* side 0 of the cutting face: x[i+1] -> x[i], outward for the cell behind the plane */
    _zCC3DHE(cc,zIndexElemNC(k0,l))->next = zIndexElemNC(k0,(l+ne-1)%ne);
    _zCC3DHE(cc,zIndexElemNC(k0,l))->prev = zIndexElemNC(k0,(l+1)%ne);
    _zCC3DHE(cc,zIndexElemNC(k0,l))->mate = zIndexElemNC(k1,l);
    /* side 1 of the cutting face: x[i] -> x[i+1], outward for the cell in front of the plane */
    _zCC3DHE(cc,zIndexElemNC(k1,l))->next = zIndexElemNC(k1,(l+1)%ne);
    _zCC3DHE(cc,zIndexElemNC(k1,l))->prev = zIndexElemNC(k1,(l+ne-1)%ne);
    _zCC3DHE(cc,zIndexElemNC(k1,l))->mate = zIndexElemNC(k0,l);
  }
  zCC3DFace(cc,cap)->he[0] = zIndexElemNC(k0,0);
  zCC3DFace(cc,cap)->he[1] = zIndexElemNC(k1,0);
  return cf;
}

/* split a face across the l-th entry of the loop (the i-th one of ws->loop) into the part behind
 * the plane and that in front of it, which belong to the cell c and the new cell cf, respectively.
 * h0 and h1 are the half-edges of the cutting face on the sides 0 and 1 along the chord. If the edge
 * from x[i+1] to x[i] already exists, it becomes an edge of the cutting face without splitting. */
static bool _zCC3DSplitCellFace(zCC3D *cc, _zCC3DCutWS *ws, const zIndexStruct *x, int i, int h0, int h1, int cf)
{
  int n, e, a, b, be, q, tb, f, g, sc, sn, cb, cfh, nb, nf, m;

  n = zArraySize(ws->loop);
  e = zIndexElemNC(ws->loop,i);
  if( zIndexElemNC(x,i) == _zCC3DHE(cc,e)->org ){
    a = e;                           /* x[i] -> w: the first half-edge in front of the plane */
    be = _zCC3DHE(cc,e)->prev;       /* -> x[i]: the last half-edge behind the plane */
  } else{
    be = e;
    a = _zCC3DHE(cc,e)->next;
  }
  tb = _zCC3DHE(cc,zIndexElemNC(ws->loop,(i+1)%n))->twin;
  if( zIndexElemNC(x,(i+1)%n) == _zCC3DHE(cc,zIndexElemNC(ws->loop,(i+1)%n))->org ){
    b = tb;                          /* w' -> x[i+1]: the last half-edge in front of the plane */
    q = _zCC3DHE(cc,tb)->next;       /* x[i+1] -> : the first half-edge behind the plane */
  } else{
    q = tb;
    b = _zCC3DHE(cc,tb)->prev;
  }
  if( q == be ){ /* the edge x[i+1] -> x[i] becomes an edge of the cutting face */
    _zCC3DSetTwin( cc, _zCC3DHE(cc,be)->twin, h0 );
    _zCC3DSetTwin( cc, be, h1 );
    return true;
  }
  f = _zCC3DHE(cc,e)->face;
  sc = _zCC3DHE(cc,e)->side;
  sn = 1 - sc;
  if( ( g = _zCC3DAddFace( cc, sc == 0 ? cf : zCC3DFace(cc,f)->cell[0], sc == 1 ? cf : zCC3DFace(cc,f)->cell[1], zCC3DFace(cc,f)->tag ) ) < 0 ) return false;
  /* chords on the side of the cell */
  if( ( cb = _zCC3DAddHalfEdge( cc, zIndexElemNC(x,i), f, sc ) ) < 0 ||
      ( cfh = _zCC3DAddHalfEdge( cc, zIndexElemNC(x,(i+1)%n), g, sc ) ) < 0 ) return false;
  _zCC3DLink( cc, be, cb ); _zCC3DLink( cc, cb, q );
  _zCC3DLink( cc, b, cfh ); _zCC3DLink( cc, cfh, a );
  for( m=a; m!=cfh; m=_zCC3DHE(cc,m)->next ) _zCC3DHE(cc,m)->face = g;
  _zCC3DHE(cc,cfh)->face = g;
  _zCC3DSetTwin( cc, cb, h0 );
  _zCC3DSetTwin( cc, cfh, h1 );
  zCC3DFace(cc,f)->he[sc] = cb;
  zCC3DFace(cc,g)->he[sc] = cfh;
  if( zCC3DFace(cc,f)->cell[sn] < 0 ) return true;
  /* chords on the other side of the face */
  if( ( nb = _zCC3DAddHalfEdge( cc, zIndexElemNC(x,(i+1)%n), f, sn ) ) < 0 ||
      ( nf = _zCC3DAddHalfEdge( cc, zIndexElemNC(x,i), g, sn ) ) < 0 ) return false;
  _zCC3DLink( cc, _zCC3DHE(cc,q)->mate, nb ); /* -> x[i+1] */
  _zCC3DLink( cc, nb, _zCC3DHE(cc,be)->mate ); /* x[i] -> */
  _zCC3DLink( cc, _zCC3DHE(cc,a)->mate, nf );
  _zCC3DLink( cc, nf, _zCC3DHE(cc,b)->mate );
  for( m=nf; ; ){
    _zCC3DHE(cc,m)->face = g;
    if( ( m = _zCC3DHE(cc,m)->next ) == nf ) break;
  }
  _zCC3DSetTwin( cc, nb, nf );
  _zCC3DSetMate( cc, nb, cb );
  _zCC3DSetMate( cc, nf, cfh );
  zCC3DFace(cc,f)->he[sn] = nb;
  zCC3DFace(cc,g)->he[sn] = nf;
  return true;
}

/* split a cell along the loop of the boundary between V1 and V2. It returns the new cell in front
 * of the plane. */
static int _zCC3DSplitCell(zCC3D *cc, int c, _zCC3DCutWS *ws, const zPlane3D *plane, int tag)
{
  zIndexStruct *x, *k0, *k1;
  int i, l, cf;

  x = _zCC3DWS( cc, _ZEO_CC3D_WS_X );
  k0 = _zCC3DWS( cc, _ZEO_CC3D_WS_K0 );
  k1 = _zCC3DWS( cc, _ZEO_CC3D_WS_K1 );
  if( !_zCC3DSplitCellVert( cc, ws, plane, x ) ||
      ( cf = _zCC3DSplitCellCap( cc, c, ws, x, k0, k1, tag ) ) < 0 ) return -1;
  for( l=0; l<zArraySize(ws->in); l++ )
    if( !_zCC3DSplitCellFace( cc, ws, x, zIndexElemNC(ws->in,l), zIndexElemNC(k0,l), zIndexElemNC(k1,l), cf ) ) return -1;
  zCC3DCell(cc,c)->he = zIndexElemNC(k0,0);
  zCC3DCell(cc,cf)->he = zIndexElemNC(k1,0);
  if( !_zCC3DUpdateCell( cc, cf ) ) return -1;
  for( i=0; i<zArraySize(x); i++ ) zAABox3DEnlarge( &zCC3DCell(cc,c)->aabb, &_zCC3DV(cc,zIndexElemNC(x,i))->p );
  return cf;
}

/* classify vertices of a cell into V1 and V2, and find the loop of the boundary between them. */
static bool _zCC3DClassify(zCC3D *cc, int c, _zCC3DCutWS *ws, int hmax, const zPlane3D *plane)
{
  int hmin;
  double smin;
  bool single;

  ws->stamp = ++cc->_stamp;
  zArraySetSize( ws->v1, 0 );
  if( !_zCC3DFindV1( cc, ws, hmax, plane ) ||
      !_zCC3DFindBoundary( cc, ws, plane ) ||
      !_zCC3DTraceLoop( cc, ws, &single ) ) return false;
  if( !single ){
    if( ( hmin = _zCC3DClimb( cc, zCC3DCell(cc,c)->he, plane, -1, &smin, zArrayBuf(ws) ) ) < 0 ) return false;
    hmin = _zCC3DToCorner( cc, hmin, plane, -1, &smin );
    if( !_zCC3DMakeV2Connected( cc, ws, hmin ) ||
        !_zCC3DFindBoundary( cc, ws, plane ) ||
        !_zCC3DTraceLoop( cc, ws, &single ) ) return false;
    if( !single ){
      ZRUNERROR( ZEO_ERR_CC3D_INCONSISTENT );
      return false;
    }
  }
  return true;
}

/* cut a cell by a plane.
 * returns 0 if the cell is behind the plane, 1 if in front of it, 2 if it is split (the new cell
 * in front of the plane is stored in *cf), and -1 if failed. */
static int _zCC3DSplit(zCC3D *cc, int c, const zPlane3D *plane, int tag, int *cf)
{
  _zCC3DCutWS ws;
  int hmax, hmin, ret = -1;
  double smax, smin;

  zAABox3DDistRangeFromPlane( &zCC3DCell(cc,c)->aabb, plane, &smin, &smax );
  if( smax <= cc->tol ) return 0;
  if( smin >= -cc->tol ) return 1;
  _zCC3DCutWSInit( cc, &ws );
  if( ( hmax = _zCC3DClimb( cc, zCC3DCell(cc,c)->he, plane, 1, &smax, zArrayBuf(&ws) ) ) < 0 ) goto TERMINATE;
  hmax = _zCC3DToCorner( cc, hmax, plane, 1, &smax );
  if( smax <= cc->tol ){
    ret = 0;
    goto TERMINATE;
  }
  /* the nearest vertex is necessary only if the start vertex is not behind the plane */
  hmin = zCC3DCell(cc,c)->he;
  if( ( smin = _zCC3DDist( cc, _zCC3DHE(cc,hmin)->org, plane ) ) >= -cc->tol &&
      ( hmin = _zCC3DClimb( cc, hmin, plane, -1, &smin, zArrayBuf(&ws) ) ) < 0 ) goto TERMINATE;
  if( smin >= -cc->tol ){
    ret = 1;
    goto TERMINATE;
  }
  if( !_zCC3DClassify( cc, c, &ws, hmax, plane ) ) goto TERMINATE;
  if( !_zCC3DCheckReuse( cc, &ws ) ){
    /* numerically inconsistent case: classify again without vertices on the plane */
    cc->_useon = false;
    if( !_zCC3DClassify( cc, c, &ws, hmax, plane ) ) goto TERMINATE;
  }
  if( ( *cf = _zCC3DSplitCell( cc, c, &ws, plane, tag ) ) >= 0 ) ret = 2;
 TERMINATE:
  cc->_useon = true;
  return ret;
}

/* ********************************************************** */
/* operations
 * ********************************************************** */

/* order of faces of a polyhedron along the Z-order curve of their barycenters, so that the start
 * vertex of hill-climbing in a cut is close to the region cut by the next plane. */
typedef struct{
  unsigned long key;
  int id;
} _zCC3DFaceOrder;

static int _zCC3DFaceOrderCmp(const void *o1, const void *o2)
{
  unsigned long k1 = ((const _zCC3DFaceOrder *)o1)->key, k2 = ((const _zCC3DFaceOrder *)o2)->key;
  return k1 < k2 ? -1 : ( k1 > k2 ? 1 : 0 );
}

/* spread lower 21 bits of an integer to every three bits. */
static unsigned long _zCC3DSpreadBits(unsigned long v)
{
  unsigned long r = 0;
  int i;

  for( i=0; i<21; i++ ) r |= ( ( v >> i ) & 1UL ) << ( 3*i );
  return r;
}

static _zCC3DFaceOrder *_zCC3DFaceOrderCreate(const zPH3D *ph, const zAABox3D *box, const zIndexStruct *sel)
{
  _zCC3DFaceOrder *order;
  zVec3D c;
  double w;
  unsigned long q[3];
  int i, j, k;

  if( !( order = zAlloc( _zCC3DFaceOrder, zArraySize(sel) ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  for( j=0; j<zArraySize(sel); j++ ){
    i = zIndexElemNC(sel,j);
    zTri3DBarycenter( zPH3DFace(ph,i), &c );
    for( k=0; k<3; k++ ){
      w = box->max.e[k] - box->min.e[k];
      q[k] = (unsigned long)( ( w > 0 ? zLimit( ( c.e[k] - box->min.e[k] ) / w, 0, 1 ) : 0 ) * 0x1fffff );
    }
    order[j].key = _zCC3DSpreadBits( q[0] ) | _zCC3DSpreadBits( q[1] ) << 1 | _zCC3DSpreadBits( q[2] ) << 2;
    order[j].id = i;
  }
  qsort( order, zArraySize(sel), sizeof(_zCC3DFaceOrder), _zCC3DFaceOrderCmp );
  return order;
}

/* cut candidate cells by planes of selected faces of a convex polyhedron, and mark those inside of it. */
static bool _zCC3DSplitConvexPH3D(zCC3D *cc, const zPH3D *ph, const zAABox3D *box, const zIndexStruct *sel, zIndexStruct *cand)
{
  _zCC3DFaceOrder *order;
  zPlane3D plane;
  int i, j, n, c, cf, ret;
  bool result = false;

  if( !( order = _zCC3DFaceOrderCreate( ph, box, sel ) ) ) return false;
  for( j=0; j<zArraySize(sel) && zArraySize(cand)>0; j++ ){
    i = order[j].id;
    if( zTri3DIsDegenerate( zPH3DFace(ph,i), cc->tol ) ) continue;
    zPlane3DCreate( &plane, zTri3DVert(zPH3DFace(ph,i),0), zTri3DNorm(zPH3DFace(ph,i)) );
    cc->_plane++;
    for( n=0, c=0; c<zArraySize(cand); c++ ){
      if( ( ret = _zCC3DSplit( cc, zIndexElemNC(cand,c), &plane, cc->_tag, &cf ) ) < 0 ) goto TERMINATE;
      if( ret != 1 ) zIndexElemNC(cand,n++) = zIndexElemNC(cand,c);
    }
    zArraySetSize( cand, n );
  }
  for( j=0; j<zArraySize(cand); j++ ) zCC3DCell(cc,zIndexElemNC(cand,j))->_cand = true;
  result = true;
 TERMINATE:
  free( order );
  return result;
}

/* Non-convex polyhedron:
 * Candidate cells are cut along the solid BSP (binary space partitioning) tree of the polyhedron
 * built by the autopartition (Thibault and Naylor, 1987). The faces of the polyhedron are divided
 * into fragments by the plane of a fragment, which are passed to the subtrees behind and in front
 * of the plane, and the cells are cut by the same plane. A region without fragments is inside of
 * the polyhedron if it is behind the plane, and outside if in front of it. The tree is not stored;
 * a subtree is not built if no cell is in its region. The topology of the cell complex is changed
 * only by the cut of convex cells, so that it is kept consistent whatever the numerical errors in
 * the tree are.
 */

/* fragment of a face of a polyhedron, which is a convex polygon. */
typedef struct{
  int face; /* face of the polyhedron */
  int vs;   /* start of the vertices in the pool */
  int vn;   /* number of vertices */
} _zCC3DFrag;

/* pool of fragments. */
ZEDA_DEF_ARRAY_CLASS( _zCC3DFragArray, _zCC3DFrag );
ZEDA_DEF_ARRAY_CLASS( _zCC3DDoubleArray, double );
typedef struct{
  const zPH3D *ph;
  double tol;
  _zCC3DFragArray frag; /* fragments */
  zVec3DArray v;        /* vertices of fragments */
  _zCC3DDoubleArray s;  /* signed distances of vertices of a fragment from a plane */
} _zCC3DFragPool;

#define _zCC3DFragElem(pool,i) zArrayElemNC(&(pool)->frag,i)
#define _zCC3DFragVert(pool,i) zArrayElemNC(&(pool)->v,i)
#define _zCC3DFragDist(pool,i) zArrayBuf(&(pool)->s)[i]

static void _zCC3DFragPoolInit(_zCC3DFragPool *pool, const zPH3D *ph, double tol)
{
  pool->ph = ph;
  pool->tol = tol;
  zArrayInit( &pool->frag );
  zArrayInit( &pool->v );
  zArrayInit( &pool->s );
}

static void _zCC3DFragPoolDestroy(_zCC3DFragPool *pool)
{
  zArrayFree( &pool->frag );
  zArrayFree( &pool->v );
  zArrayFree( &pool->s );
  _zCC3DFragPoolInit( pool, NULL, 0 );
}

/* add a fragment of a face, whose vertices are to be added after it. */
static int _zCC3DFragAdd(_zCC3DFragPool *pool, int face)
{
  _zCC3DFrag *frag;

  _zCC3DArrayPush( &pool->frag, _zCC3DFrag, frag );
  if( !frag ) return -1;
  frag->face = face;
  frag->vs = zArraySize(&pool->v);
  frag->vn = 0;
  return zArraySize(&pool->frag) - 1;
}

/* add a vertex to the last fragment. */
static bool _zCC3DFragAddVert(_zCC3DFragPool *pool, const zVec3D *p)
{
  zVec3D *v;

  _zCC3DArrayPush( &pool->v, zVec3D, v );
  if( !v ) return false;
  zVec3DCopy( p, v );
  _zCC3DFragElem(pool,zArraySize(&pool->frag)-1)->vn++;
  return true;
}

/* plane of a fragment. */
static zPlane3D *_zCC3DFragPlane(_zCC3DFragPool *pool, int f, zPlane3D *plane)
{
  const zTri3D *tri = zPH3DFace(pool->ph,_zCC3DFragElem(pool,f)->face);
  return zPlane3DCreate( plane, zTri3DVert(tri,0), zTri3DNorm(tri) );
}

/* classify a fragment with respect to a plane: -1 behind, 1 in front, 0 on the plane, 2 across it.
 * the signed distances of the vertices are stored in pool->s, which are zero if within tolerance. */
static int _zCC3DFragClassify(_zCC3DFragPool *pool, int f, const zPlane3D *plane)
{
  zVec3D d;
  int i;
  bool back = false, front = false;

  if( zArrayCapacity(&pool->s) < _zCC3DFragElem(pool,f)->vn ){ /* used as a buffer regardless of the size */
    zArrayExpand( &pool->s, double, _zCC3DFragElem(pool,f)->vn );
    if( zArraySize(&pool->s) != _zCC3DFragElem(pool,f)->vn ) return -2;
  }
  for( i=0; i<_zCC3DFragElem(pool,f)->vn; i++ ){
    zVec3DSub( _zCC3DFragVert(pool,_zCC3DFragElem(pool,f)->vs+i), zPlane3DOrg(plane), &d );
    _zCC3DFragDist(pool,i) = zVec3DInnerProd( &d, zPlane3DNorm(plane) );
    if( _zCC3DFragDist(pool,i) < -pool->tol ) back = true;
    else if( _zCC3DFragDist(pool,i) > pool->tol ) front = true;
    else _zCC3DFragDist(pool,i) = 0;
  }
  return back ? ( front ? 2 : -1 ) : ( front ? 1 : 0 );
}

/* the part of a fragment across a plane behind it (sign=-1) or in front of it (sign=1), where the
 * signed distances of the vertices have to be stored in pool->s by _zCC3DFragClassify(). */
static int _zCC3DFragClip(_zCC3DFragPool *pool, int f, double sign)
{
  zVec3D p;
  int i, j, n, nf;
  double si, sj;

  if( ( nf = _zCC3DFragAdd( pool, _zCC3DFragElem(pool,f)->face ) ) < 0 ) return -1;
  n = _zCC3DFragElem(pool,f)->vn;
  for( i=0; i<n; i++ ){
    j = ( i + 1 ) % n;
    si = sign * _zCC3DFragDist(pool,i);
    sj = sign * _zCC3DFragDist(pool,j);
    if( si >= 0 ){ /* copied, since pool->v might be reallocated */
      zVec3DCopy( _zCC3DFragVert(pool,_zCC3DFragElem(pool,f)->vs+i), &p );
      if( !_zCC3DFragAddVert( pool, &p ) ) return -1;
    }
    if( ( si > 0 && sj < 0 ) || ( si < 0 && sj > 0 ) ){
      _zVec3DInterDiv( _zCC3DFragVert(pool,_zCC3DFragElem(pool,f)->vs+i), _zCC3DFragVert(pool,_zCC3DFragElem(pool,f)->vs+j), si/(si-sj), &p );
      if( !_zCC3DFragAddVert( pool, &p ) ) return -1;
    }
  }
  return nf;
}

/* choose a fragment as the splitter, which divides the fewest fragments among a few candidates. */
#define _ZEO_CC3D_SPLITTER_CAND_NUM   5
#define _ZEO_CC3D_SPLITTER_SAMPLE_NUM 64
static int _zCC3DFragChooseSplitter(_zCC3DFragPool *pool, const int *frag, int n)
{
  zPlane3D plane;
  int m, k, i, step, f, best = frag[0], score, bestscore = INT_MAX, nb, nf, ns;

  if( n <= 1 ) return best;
  m = zMin( n, _ZEO_CC3D_SPLITTER_CAND_NUM );
  step = zMax( 1, n / _ZEO_CC3D_SPLITTER_SAMPLE_NUM );
  for( k=0; k<m; k++ ){
    f = frag[( 2*k + 1 ) * n / ( 2*m )];
    _zCC3DFragPlane( pool, f, &plane );
    for( nb=nf=ns=0, i=0; i<n; i+=step )
      switch( _zCC3DFragClassify( pool, frag[i], &plane ) ){
      case -1: nb++; break;
      case  1: nf++; break;
      case  2: ns++; break;
      case -2: return -1;
      default: ;
      }
    if( ( score = 8 * ns + abs( nf - nb ) ) < bestscore ){
      bestscore = score;
      best = f;
    }
  }
  return best;
}

/* task of the autopartition: fragments and cells in a region. */
typedef struct{
  int fs, fn; /* fragments in the stack */
  int cs, cn; /* cells in the stack */
  bool in;    /* the region is inside of the polyhedron if no fragment is in it */
} _zCC3DBSPTask;

ZEDA_DEF_ARRAY_CLASS( _zCC3DBSPTaskStack, _zCC3DBSPTask );

/* push a task with fragments and cells in a region. */
static bool _zCC3DBSPTaskPush(_zCC3DBSPTaskStack *task, zIndexStruct *fstack, const zIndexStruct *frag, zIndexStruct *cstack, const zIndexStruct *cell, bool in)
{
  _zCC3DBSPTask *t;
  int i;

  if( zArraySize(cell) == 0 ) return true; /* no cell in the region */
  _zCC3DArrayPush( task, _zCC3DBSPTask, t );
  if( !t ) return false;
  t->fs = zArraySize(fstack); t->fn = zArraySize(frag);
  t->cs = zArraySize(cstack); t->cn = zArraySize(cell);
  t->in = in;
  for( i=0; i<zArraySize(frag); i++ )
    if( !_zCC3DIndexPush( fstack, zIndexElemNC(frag,i) ) ) return false;
  for( i=0; i<zArraySize(cell); i++ )
    if( !_zCC3DIndexPush( cstack, zIndexElemNC(cell,i) ) ) return false;
  return true;
}

/* add a fragment of a face of a polyhedron clipped by a region, which is given by the six planes of
 * its faces (NULL for no region). */
static bool _zCC3DFragAddFace(_zCC3DFragPool *pool, int face, const zPlane3D *region, zIndexStruct *frag)
{
  int f, k;

  if( ( f = _zCC3DFragAdd( pool, face ) ) < 0 ||
      !_zCC3DFragAddVert( pool, zTri3DVert(zPH3DFace(pool->ph,face),0) ) ||
      !_zCC3DFragAddVert( pool, zTri3DVert(zPH3DFace(pool->ph,face),1) ) ||
      !_zCC3DFragAddVert( pool, zTri3DVert(zPH3DFace(pool->ph,face),2) ) ) return false;
  if( region ){
    for( k=0; k<6; k++ ){ /* the region is behind its six planes */
      switch( _zCC3DFragClassify( pool, f, &region[k] ) ){
      case  1: return true; /* out of the region */
      case  2: if( ( f = _zCC3DFragClip( pool, f, -1 ) ) < 0 ) return false; break;
      case -2: return false;
      default: ;
      }
    }
  }
  return _zCC3DIndexPush( frag, f );
}

/* workspace of the autopartition. */
typedef struct{
  _zCC3DFragPool pool;          /* fragments of faces of the polyhedron */
  _zCC3DBSPTaskStack task;      /* tasks */
  zIndexStruct fstack, cstack;  /* fragments and cells of the tasks */
  zIndexStruct frag;            /* fragments of the current task */
  zIndexStruct fb, ff, cb, cf;  /* fragments and cells behind and in front of the splitter */
} _zCC3DBSPWS;

/* initialize the workspace of the autopartition. */
static void _zCC3DBSPWSInit(_zCC3DBSPWS *ws, const zPH3D *ph, double tol)
{
  _zCC3DFragPoolInit( &ws->pool, ph, tol );
  zArrayInit( &ws->task );
  zArrayInit( &ws->fstack ); zArrayInit( &ws->cstack ); zArrayInit( &ws->frag );
  zArrayInit( &ws->fb ); zArrayInit( &ws->ff ); zArrayInit( &ws->cb ); zArrayInit( &ws->cf );
}

/* destroy the workspace of the autopartition. */
static void _zCC3DBSPWSDestroy(_zCC3DBSPWS *ws)
{
  zArrayFree( &ws->task );
  zArrayFree( &ws->fstack ); zArrayFree( &ws->cstack ); zArrayFree( &ws->frag );
  zArrayFree( &ws->fb ); zArrayFree( &ws->ff ); zArrayFree( &ws->cb ); zArrayFree( &ws->cf );
  _zCC3DFragPoolDestroy( &ws->pool );
}

/* the initial fragments of selected faces of a polyhedron clipped by a region (NULL for no region).
 * Degenerate faces are excluded, since they cannot be splitters. */
static bool _zCC3DBSPInitFrag(_zCC3DBSPWS *ws, const zPH3D *ph, const zAABox3D *region, const zIndexStruct *sel, double tol)
{
  zPlane3D rplane[6], *rp = NULL;
  int i;

  if( region ) rp = zAABox3DFaceToPlane3D6( region, rplane );
  for( i=0; i<zArraySize(sel); i++ ){
    if( zTri3DIsDegenerate( zPH3DFace(ph,zIndexElemNC(sel,i)), tol ) ) continue;
    if( !_zCC3DFragAddFace( &ws->pool, zIndexElemNC(sel,i), rp, &ws->frag ) ) return false;
  }
  if( zArraySize(&ws->frag) == 0 ){
    ZRUNERROR( ZEO_ERR_EMPTYSET );
    return false;
  }
  return true;
}

/* split the cells of a task by a plane into those behind it (ws->cb) and those in front of it
 * (ws->cf). The cells are popped from the stack. */
static bool _zCC3DBSPSplitCells(zCC3D *cc, _zCC3DBSPWS *ws, const _zCC3DBSPTask *t, const zPlane3D *plane)
{
  int i, c, cnew, ret;

  zArraySetSize( &ws->cb, 0 ); zArraySetSize( &ws->cf, 0 );
  for( i=0; i<t->cn; i++ ){
    c = zIndexElemNC(&ws->cstack,t->cs+i);
    if( ( ret = _zCC3DSplit( cc, c, plane, cc->_tag, &cnew ) ) < 0 ) return false;
    if( !_zCC3DIndexPush( ret == 1 ? &ws->cf : &ws->cb, c ) ||
        ( ret == 2 && !_zCC3DIndexPush( &ws->cf, cnew ) ) ) return false;
  }
  zArraySetSize( &ws->cstack, t->cs );
  return true;
}

/* classify the fragments of the current task into those behind the plane of the splitter (ws->fb)
 * and those in front of it (ws->ff), where fragments across the plane are clipped. The splitter and
 * fragments on the plane are consumed. Fragments are not stored for a side without cells. */
static bool _zCC3DBSPSplitFrags(_zCC3DBSPWS *ws, int splitter, const zPlane3D *plane)
{
  int i, f, ret;

  zArraySetSize( &ws->fb, 0 ); zArraySetSize( &ws->ff, 0 );
  for( i=0; i<zArraySize(&ws->frag); i++ ){
    if( ( f = zIndexElemNC(&ws->frag,i) ) == splitter ) continue;
    switch( _zCC3DFragClassify( &ws->pool, f, plane ) ){
    case -1: if( zArraySize(&ws->cb) > 0 && !_zCC3DIndexPush( &ws->fb, f ) ) return false; break;
    case  1: if( zArraySize(&ws->cf) > 0 && !_zCC3DIndexPush( &ws->ff, f ) ) return false; break;
    case  2:
      if( zArraySize(&ws->cb) > 0 && ( ( ret = _zCC3DFragClip( &ws->pool, f, -1 ) ) < 0 || !_zCC3DIndexPush( &ws->fb, ret ) ) ) return false;
      if( zArraySize(&ws->cf) > 0 && ( ( ret = _zCC3DFragClip( &ws->pool, f,  1 ) ) < 0 || !_zCC3DIndexPush( &ws->ff, ret ) ) ) return false;
      break;
    case -2: return false;
    default: ;
    }
  }
  return true;
}

/* cut candidate cells along the solid BSP tree of selected faces of a polyhedron, and mark those
 * inside of it. If a region is given, the fragments are clipped by it, so that an empty region of
 * the tree is adjacent to the fragment of the last splitter within the region; the candidate cells
 * have to be in the region. */
static bool _zCC3DSplitBSPPH3D(zCC3D *cc, const zPH3D *ph, const zAABox3D *region, const zIndexStruct *sel, zIndexStruct *cand)
{
  _zCC3DBSPWS ws;
  _zCC3DBSPTask t;
  zPlane3D plane;
  int i, splitter;
  bool result = false;

  _zCC3DBSPWSInit( &ws, ph, cc->tol );
  if( !_zCC3DBSPInitFrag( &ws, ph, region, sel, cc->tol ) ||
      !_zCC3DBSPTaskPush( &ws.task, &ws.fstack, &ws.frag, &ws.cstack, cand, false ) ) goto TERMINATE;
  while( zArraySize(&ws.task) > 0 ){
    t = *zArrayHead(&ws.task);
    zArraySetSize( &ws.task, zArraySize(&ws.task)-1 );
    if( t.fn == 0 ){ /* leaf */
      if( t.in )
        for( i=0; i<t.cn; i++ ) zCC3DCell(cc,zIndexElemNC(&ws.cstack,t.cs+i))->_cand = true;
      zArraySetSize( &ws.fstack, t.fs );
      zArraySetSize( &ws.cstack, t.cs );
      continue;
    }
    /* the fragments and cells of the task are on the top of the stacks */
    zArraySetSize( &ws.frag, 0 );
    for( i=0; i<t.fn; i++ )
      if( !_zCC3DIndexPush( &ws.frag, zIndexElemNC(&ws.fstack,t.fs+i) ) ) goto TERMINATE;
    zArraySetSize( &ws.fstack, t.fs );
    if( ( splitter = _zCC3DFragChooseSplitter( &ws.pool, zArrayBuf(&ws.frag), zArraySize(&ws.frag) ) ) < 0 ) goto TERMINATE;
    _zCC3DFragPlane( &ws.pool, splitter, &plane );
    cc->_plane++;
    if( !_zCC3DBSPSplitCells( cc, &ws, &t, &plane ) ||
        !_zCC3DBSPSplitFrags( &ws, splitter, &plane ) ||
        !_zCC3DBSPTaskPush( &ws.task, &ws.fstack, &ws.ff, &ws.cstack, &ws.cf, false ) ||
        !_zCC3DBSPTaskPush( &ws.task, &ws.fstack, &ws.fb, &ws.cstack, &ws.cb, true ) ) goto TERMINATE;
  }
  result = true;
 TERMINATE:
  _zCC3DBSPWSDestroy( &ws );
  return result;
}

/* select faces of a polyhedron whose axis-aligned bounding boxes overlap a region (all faces if the
 * region is NULL). It is also checked if any face actually intersects the region. */
static bool _zCC3DPH3DSelectFaces(const zPH3D *ph, const zAABox3D *region, double tol, zIndexStruct *sel, bool *hit)
{
  _zCC3DFragPool pool;
  zIndexStruct frag;
  zPlane3D rplane[6];
  const zTri3D *tri;
  double lo, hi;
  int i, j, k;
  bool ret = false;

  *hit = region == NULL;
  for( i=0; i<zPH3DFaceNum(ph); i++ ){
    if( region ){
      tri = zPH3DFace(ph,i);
      for( k=0; k<3; k++ ){
        lo = hi = zTri3DVert(tri,0)->e[k];
        for( j=1; j<3; j++ ){
          lo = zMin( lo, zTri3DVert(tri,j)->e[k] );
          hi = zMax( hi, zTri3DVert(tri,j)->e[k] );
        }
        if( hi < region->min.e[k] - tol || lo > region->max.e[k] + tol ) break;
      }
      if( k < 3 ) continue;
    }
    if( !_zCC3DIndexPush( sel, i ) ) return false;
  }
  if( *hit ) return true;
  /* a face that remains after being clipped by the region */
  zAABox3DFaceToPlane3D6( region, rplane );
  _zCC3DFragPoolInit( &pool, ph, tol );
  zArrayInit( &frag );
  for( i=0; i<zArraySize(sel) && zArraySize(&frag)==0; i++ ){
    if( zTri3DIsDegenerate( zPH3DFace(ph,zIndexElemNC(sel,i)), tol ) ) continue; /* not used for the cut */
    if( !_zCC3DFragAddFace( &pool, zIndexElemNC(sel,i), rplane, &frag ) ) goto TERMINATE;
  }
  *hit = zArraySize(&frag) > 0;
  ret = true;
 TERMINATE:
  zArrayFree( &frag );
  _zCC3DFragPoolDestroy( &pool );
  return ret;
}

/* mark cells of a given label inside of a polyhedron as candidates by cutting them. The polyhedron
 * is assumed to satisfy the condition, which is not checked here.
 * If a region is given, only the faces of the polyhedron in the region are used, where the candidate
 * cells have to be in the region. For a convex polyhedron, the part of the region inside of the
 * polyhedron is bounded by the planes of the faces in the region if any. For a general polyhedron,
 * see the explanation of the solid BSP tree. If no face is in the region, the region is entirely
 * inside or outside of the polyhedron. */
static bool _zCC3DSplitPH3D(zCC3D *cc, const zPH3D *ph, bool solid, bool convex, const zAABox3D *region)
{
  zIndexStruct cand, sel;
  zAABox3D box;
  zVec3D center;
  int c;
  bool hit, result = false;

  cc->_tag++; /* tag of faces made by the operation, which is renewed even if no face is made */
  for( c=0; c<zCC3DCellNum(cc); c++ ) zCC3DCell(cc,c)->_cand = false;
  if( !zPH3DAABB( ph, &box ) ){
    ZRUNERROR( ZEO_ERR_EMPTYSET );
    return false;
  }
  zArrayInit( &cand );
  zArrayInit( &sel );
  for( c=0; c<zCC3DCellNum(cc); c++ )
    if( zCC3DCell(cc,c)->solid == solid && zColChkAABox3D( &box, &zCC3DCell(cc,c)->aabb, cc->tol ) )
      if( !_zCC3DIndexPush( &cand, c ) ) goto TERMINATE;
  if( zArraySize(&cand) == 0 ){
    result = true;
    goto TERMINATE;
  }
  if( !_zCC3DPH3DSelectFaces( ph, region, cc->tol, &sel, &hit ) ) goto TERMINATE;
  if( !hit ){ /* no face in the region */
    zAABox3DCenter( region, &center );
    if( zPH3DPointIsInside( ph, &center, 0 ) )
      for( c=0; c<zArraySize(&cand); c++ ) zCC3DCell(cc,zIndexElemNC(&cand,c))->_cand = true;
    result = true;
    goto TERMINATE;
  }
  result = convex ?
    _zCC3DSplitConvexPH3D( cc, ph, &box, &sel, &cand ) : _zCC3DSplitBSPPH3D( cc, ph, region, &sel, &cand );
 TERMINATE:
  zArrayFree( &cand );
  zArrayFree( &sel );
  return result;
}

/* check if a polyhedron satisfies the condition for operations, and if it is convex. */
static bool _zCC3DPH3DCheck(const zPH3D *ph, bool *convex)
{
  if( !zPH3DIsClosed( ph ) ){
    ZRUNERROR( ZEO_ERR_CC3D_OPENPH );
    return false;
  }
  if( zPH3DVolume( ph ) <= 0 ){
    ZRUNERROR( ZEO_ERR_CC3D_INVERTEDPH );
    return false;
  }
  *convex = zPH3DIsConvex( ph );
  return true;
}

/* ********************************************************** */
/* enlargement of the universe
 * ********************************************************** */

/* The universe is enlarged by surrounding the old one with 26 boxes, which are the 3x3x3 grid boxes
 * except the center one. The faces on the boundary of the old universe are shared by the boxes
 * adjacent to them, and the vertices on the edges of the old universe are inserted into the edges
 * of the faces between the surrounding boxes. Since vertices on the boundary of the universe are
 * exactly on it (see the cut of a cell), they are identified by exact comparisons of coordinates. */

/* code of a coordinate with respect to the old universe: 1 on the minimum, 2 on the maximum. */
static int _zCC3DBoundCode(const zCC3D *cc, int v, int k)
{
  const zVec3D *p = &_zCC3DV(cc,v)->p;
  return p->e[k] == cc->universe.min.e[k] ? 1 : ( p->e[k] == cc->universe.max.e[k] ? 2 : 0 );
}

/* edge of the old universe on which a segment between two vertices lies (-1 if none).
 * The edge is identified by the free axis k and the codes of the other two axes. */
static int _zCC3DOldEdgeID(const zCC3D *cc, int u, int v)
{
  int k, k1, k2, c1, c2;

  for( k=0; k<3; k++ ){
    k1 = (k+1)%3; k2 = (k+2)%3;
    if( ( c1 = _zCC3DBoundCode( cc, u, k1 ) ) == 0 || c1 != _zCC3DBoundCode( cc, v, k1 ) ) continue;
    if( ( c2 = _zCC3DBoundCode( cc, u, k2 ) ) == 0 || c2 != _zCC3DBoundCode( cc, v, k2 ) ) continue;
    return k*4 + (c1-1) + 2*(c2-1);
  }
  return -1;
}

/* identifier of a grid point (a,b,c), each of which is from 0 to 3. */
#define _zCC3DGridID(a,b,c) ( (a) + 4*( (b) + 4*(c) ) )
/* identifier of a grid box (i,j,k), each of which is from 0 to 2 (13 for the old universe). */
#define _zCC3DBoxID(i,j,k)  ( (i) + 3*( (j) + 3*(k) ) )
#define _ZEO_CC3D_BOX_CENTER   13

/* add a side of a face as a loop of half-edges. */
static bool _zCC3DAddFaceSide(zCC3D *cc, int f, int side, const int *vert, int n)
{
  int i, h0;

  h0 = _zCC3DHENum(cc);
  for( i=0; i<n; i++ )
    if( _zCC3DAddHalfEdge( cc, vert[i], f, side ) < 0 ) return false;
  for( i=0; i<n; i++ ){
    _zCC3DHE(cc,h0+i)->next = h0 + (i+1)%n;
    _zCC3DHE(cc,h0+i)->prev = h0 + (i+n-1)%n;
  }
  zCC3DFace(cc,f)->he[side] = h0;
  return true;
}

/* pair twins of half-edges of a cell. */
typedef struct{
  int v1, v2; /* smaller and larger vertices */
  int he;
} _zCC3DEdgeKey;

static int _zCC3DEdgeKeyCmp(const void *k1, const void *k2)
{
  const _zCC3DEdgeKey *a = (const _zCC3DEdgeKey *)k1, *b = (const _zCC3DEdgeKey *)k2;
  if( a->v1 != b->v1 ) return a->v1 < b->v1 ? -1 : 1;
  return a->v2 < b->v2 ? -1 : ( a->v2 > b->v2 ? 1 : 0 );
}

static bool _zCC3DPairTwins(zCC3D *cc, zIndexStruct *hes)
{
  _zCC3DEdgeKey *key;
  int i, u, v;
  bool ret = false;

  if( !( key = zAlloc( _zCC3DEdgeKey, zArraySize(hes) ) ) ){
    ZALLOCERROR();
    return false;
  }
  for( i=0; i<zArraySize(hes); i++ ){
    u = _zCC3DHE(cc,zIndexElemNC(hes,i))->org;
    v = _zCC3DTarget( cc, zIndexElemNC(hes,i) );
    key[i].v1 = zMin( u, v );
    key[i].v2 = zMax( u, v );
    key[i].he = zIndexElemNC(hes,i);
  }
  qsort( key, zArraySize(hes), sizeof(_zCC3DEdgeKey), _zCC3DEdgeKeyCmp );
  for( i=0; i<zArraySize(hes); i+=2 ){
    if( i+1 >= zArraySize(hes) || _zCC3DEdgeKeyCmp( &key[i], &key[i+1] ) != 0 ||
        ( i+2 < zArraySize(hes) && _zCC3DEdgeKeyCmp( &key[i], &key[i+2] ) == 0 ) ||
        _zCC3DHE(cc,key[i].he)->org == _zCC3DHE(cc,key[i+1].he)->org ){
      ZRUNERROR( ZEO_ERR_CC3D_INCONSISTENT );
      goto TERMINATE;
    }
    _zCC3DHE(cc,key[i].he)->twin = key[i+1].he;
    _zCC3DHE(cc,key[i+1].he)->twin = key[i].he;
  }
  ret = true;
 TERMINATE:
  free( key );
  return ret;
}

/* workspace for the enlargement of the universe.
 * The new universe is divided into 3x3x3 boxes by a grid, where the center box is the old universe.
 * The 26 surrounding boxes are added as void cells. */
typedef struct{
  zAABox3D uv;      /* the new universe */
  double grid[3][4]; /* grid planes along the axes */
  int gid[64];      /* vertices at the grid points */
  int cell[27];     /* cells of the boxes (-1 for the center box) */
  int nf0;          /* number of faces of the old universe */
  int *nb;          /* two neighbors of each vertex on edges of the old universe */
  zIndexStruct chain; /* chains of vertices on the edges of the old universe */
  int chainstart[12], chainlen[12];
  zIndexStruct poly;  /* vertices of a face */
  zIndexStruct hes;   /* half-edges of a box */
} _zCC3DEnlargeWS;

/* the new universe that includes the old one and a box with a margin, and the grid. */
static void _zCC3DEnlargeGrid(zCC3D *cc, const zAABox3D *box, _zCC3DEnlargeWS *ws)
{
  double d;
  int k;

  for( d=0, k=0; k<3; k++ ) d = zMax( d, box->max.e[k] - box->min.e[k] );
  if( d <= 0 )
    for( k=0; k<3; k++ ) d = zMax( d, cc->universe.max.e[k] - cc->universe.min.e[k] );
  for( k=0; k<3; k++ ){
    ws->uv.min.e[k] = zMin( cc->universe.min.e[k], box->min.e[k] ) - d;
    ws->uv.max.e[k] = zMax( cc->universe.max.e[k], box->max.e[k] ) + d;
    ws->grid[k][0] = ws->uv.min.e[k];
    ws->grid[k][1] = cc->universe.min.e[k];
    ws->grid[k][2] = cc->universe.max.e[k];
    ws->grid[k][3] = ws->uv.max.e[k];
  }
}

/* neighbors of vertices on the edges of the old universe, where corners are excluded since they are
 * on three edges. */
static bool _zCC3DEnlargeNeighbor(zCC3D *cc, _zCC3DEnlargeWS *ws)
{
  int i, f, h, u, v;

  if( !( ws->nb = zAlloc( int, 2*zCC3DVertNum(cc) ) ) ){
    ZALLOCERROR();
    return false;
  }
  for( i=0; i<2*zCC3DVertNum(cc); i++ ) ws->nb[i] = -1;
  for( f=0; f<zCC3DFaceNum(cc); f++ ){
    if( zCC3DFace(cc,f)->cell[1] >= 0 ) continue; /* not on the boundary of the universe */
    h = zCC3DFace(cc,f)->he[0];
    do{
      u = _zCC3DHE(cc,h)->org;
      v = _zCC3DTarget( cc, h );
      if( _zCC3DOldEdgeID( cc, u, v ) >= 0 ){
        if( ws->nb[2*u] != v && ws->nb[2*u+1] != v ) ws->nb[2*u+( ws->nb[2*u] < 0 ? 0 : 1 )] = v;
        if( ws->nb[2*v] != u && ws->nb[2*v+1] != u ) ws->nb[2*v+( ws->nb[2*v] < 0 ? 0 : 1 )] = u;
      }
      h = _zCC3DHE(cc,h)->next;
    } while( h != zCC3DFace(cc,f)->he[0] );
  }
  return true;
}

/* the first vertex next to a corner u on the e-th edge of the old universe. */
static int _zCC3DEnlargeChainHead(zCC3D *cc, int u, int e)
{
  int f, h;

  for( f=0; f<zCC3DFaceNum(cc); f++ ){
    if( zCC3DFace(cc,f)->cell[1] >= 0 ) continue;
    h = zCC3DFace(cc,f)->he[0];
    do{
      if( _zCC3DHE(cc,h)->org == u && _zCC3DOldEdgeID( cc, u, _zCC3DTarget( cc, h ) ) == e )
        return _zCC3DTarget( cc, h );
      h = _zCC3DHE(cc,h)->next;
    } while( h != zCC3DFace(cc,f)->he[0] );
  }
  return -1;
}

/* chains of vertices on the edges of the old universe from the smaller corner to the larger one;
 * corners themselves are not stored. It returns -1 if inconsistent. */
static int _zCC3DEnlargeChain(zCC3D *cc, _zCC3DEnlargeWS *ws)
{
  int e, k, k1, k2, idx[3], u, v, n, a, b;

  for( e=0; e<12; e++ ){
    k = e / 4; k1 = (k+1)%3; k2 = (k+2)%3;
    idx[k] = 1; idx[k1] = 1 + (e%2); idx[k2] = 1 + (e/2)%2;
    u = cc->_corner[(idx[0]-1)|(idx[1]-1)<<1|(idx[2]-1)<<2];
    idx[k] = 2;
    v = cc->_corner[(idx[0]-1)|(idx[1]-1)<<1|(idx[2]-1)<<2];
    ws->chainstart[e] = zArraySize(&ws->chain);
    if( ( n = _zCC3DEnlargeChainHead( cc, u, e ) ) < 0 ) return -1;
    for( a=u; n!=v; ){
      if( !_zCC3DIndexPush( &ws->chain, n ) ) return 0;
      if( zArraySize(&ws->chain) > zCC3DVertNum(cc) ) return -1;
      b = ws->nb[2*n] == a ? ws->nb[2*n+1] : ws->nb[2*n];
      if( b < 0 ) return -1;
      a = n;
      n = b;
    }
    ws->chainlen[e] = zArraySize(&ws->chain) - ws->chainstart[e];
  }
  return 1;
}

/* vertices at the grid points and void cells of the surrounding boxes. */
static bool _zCC3DEnlargeGridCell(zCC3D *cc, _zCC3DEnlargeWS *ws)
{
  zVec3D p;
  int a, b, c, i;

  for( c=0; c<4; c++ )
    for( b=0; b<4; b++ )
      for( a=0; a<4; a++ ){
        if( a >= 1 && a <= 2 && b >= 1 && b <= 2 && c >= 1 && c <= 2 ){
          ws->gid[_zCC3DGridID(a,b,c)] = cc->_corner[(a-1)|(b-1)<<1|(c-1)<<2];
          continue;
        }
        zVec3DCreate( &p, ws->grid[0][a], ws->grid[1][b], ws->grid[2][c] );
        if( ( ws->gid[_zCC3DGridID(a,b,c)] = _zCC3DAddVert( cc, &p ) ) < 0 ) return false;
      }
  for( c=0; c<3; c++ )
    for( b=0; b<3; b++ )
      for( a=0; a<3; a++ ){
        if( _zCC3DBoxID(a,b,c) == _ZEO_CC3D_BOX_CENTER ){
          ws->cell[_ZEO_CC3D_BOX_CENTER] = -1;
          continue;
        }
        if( ( i = _zCC3DAddCell( cc, false ) ) < 0 ) return false;
        ws->cell[_zCC3DBoxID(a,b,c)] = i;
        zVec3DCreate( &zCC3DCell(cc,i)->aabb.min, ws->grid[0][a], ws->grid[1][b], ws->grid[2][c] );
        zVec3DCreate( &zCC3DCell(cc,i)->aabb.max, ws->grid[0][a+1], ws->grid[1][b+1], ws->grid[2][c+1] );
      }
  return true;
}

/* reverse the order of vertices of a face. */
static void _zCC3DEnlargePolyReverse(zIndexStruct *poly)
{
  int i;

  for( i=0; i<zArraySize(poly)/2; i++ )
    zSwap( int, zIndexElemNC(poly,i), zIndexElemNC(poly,zArraySize(poly)-1-i) );
}

/* vertices of a face of a grid box, given by four corners counterclockwise, where the vertices on
 * edges of the old universe are inserted between corners. */
static bool _zCC3DEnlargeFacePoly(_zCC3DEnlargeWS *ws, int corner[][3])
{
  int i, i1, j, e, ek, ek1, ek2;

  zArraySetSize( &ws->poly, 0 );
  for( i=0; i<4; i++ ){
    i1 = (i+1)%4;
    if( !_zCC3DIndexPush( &ws->poly, ws->gid[_zCC3DGridID(corner[i][0],corner[i][1],corner[i][2])] ) ) return false;
    for( j=0; j<3; j++ ) /* an edge of the old universe connects corners within the center box */
      if( corner[i][j] < 1 || corner[i][j] > 2 || corner[i1][j] < 1 || corner[i1][j] > 2 ) break;
    if( j < 3 ) continue;
    for( e=0; e<12; e++ ){
      ek = e / 4; ek1 = (ek+1)%3; ek2 = (ek+2)%3;
      if( corner[i][ek] == corner[i1][ek] ) continue;
      if( corner[i][ek1] != 1 + (e%2) || corner[i][ek2] != 1 + (e/2)%2 ) continue;
      if( corner[i][ek] < corner[i1][ek] ){
        for( j=0; j<ws->chainlen[e]; j++ )
          if( !_zCC3DIndexPush( &ws->poly, zIndexElemNC(&ws->chain,ws->chainstart[e]+j) ) ) return false;
      } else{
        for( j=ws->chainlen[e]-1; j>=0; j-- )
          if( !_zCC3DIndexPush( &ws->poly, zIndexElemNC(&ws->chain,ws->chainstart[e]+j) ) ) return false;
      }
      break;
    }
  }
  return true;
}

/* add a face of the polygon in ws->poly between cells blk[0] and blk[1] (-1 for outside of the
 * universe), and set the mates of the half-edges on its both sides. */
static bool _zCC3DEnlargeFaceAdd(zCC3D *cc, _zCC3DEnlargeWS *ws, int blk[])
{
  int f, h, j;

  if( blk[0] < 0 ){ /* a face on the boundary of the universe is outward for the inner cell */
    _zCC3DEnlargePolyReverse( &ws->poly );
    blk[0] = blk[1];
    blk[1] = -1;
  }
  if( ( f = _zCC3DAddFace( cc, blk[0], blk[1], 0 ) ) < 0 ||
      !_zCC3DAddFaceSide( cc, f, 0, zArrayBuf(&ws->poly), zArraySize(&ws->poly) ) ) return false;
  if( blk[1] < 0 ) return true;
  _zCC3DEnlargePolyReverse( &ws->poly );
  if( !_zCC3DAddFaceSide( cc, f, 1, zArrayBuf(&ws->poly), zArraySize(&ws->poly) ) ) return false;
  h = zCC3DFace(cc,f)->he[0];
  do{
    /* the mate of u->v on side 1 starts at v */
    for( j=zCC3DFace(cc,f)->he[1]; _zCC3DHE(cc,j)->org != _zCC3DTarget( cc, h ); j=_zCC3DHE(cc,j)->next );
    _zCC3DSetMate( cc, h, j );
    h = _zCC3DHE(cc,h)->next;
  } while( h != zCC3DFace(cc,f)->he[0] );
  return true;
}

/* faces between grid boxes perpendicular to the k-axis at the grid plane a, except the boundary of
 * the old universe. */
static bool _zCC3DEnlargeFace(zCC3D *cc, _zCC3DEnlargeWS *ws)
{
  int k, k1, k2, a, b, c, i, side, idx[3], blk[2], corner[4][3];

  for( k=0; k<3; k++ ){
    k1 = (k+1)%3; k2 = (k+2)%3;
    for( a=0; a<4; a++ )
      for( b=0; b<3; b++ )
        for( c=0; c<3; c++ ){
          for( side=0; side<2; side++ ){
            idx[k] = a - 1 + side; idx[k1] = b; idx[k2] = c;
            blk[side] = idx[k] < 0 || idx[k] > 2 ? -1 : ws->cell[_zCC3DBoxID(idx[0],idx[1],idx[2])];
          }
          if( blk[0] < 0 && blk[1] < 0 ) continue;
          idx[k] = a - 1; idx[k1] = b; idx[k2] = c;
          if( ( idx[k] >= 0 && _zCC3DBoxID(idx[0],idx[1],idx[2]) == _ZEO_CC3D_BOX_CENTER ) ||
              ( ++idx[k] <= 2 && _zCC3DBoxID(idx[0],idx[1],idx[2]) == _ZEO_CC3D_BOX_CENTER ) )
            continue; /* the boundary of the old universe */
          /* corners counterclockwise about the k-axis */
          for( i=0; i<4; i++ ){
            corner[i][k] = a;
            corner[i][k1] = b + ( i == 1 || i == 2 );
            corner[i][k2] = c + ( i >= 2 );
          }
          if( !_zCC3DEnlargeFacePoly( ws, corner ) || !_zCC3DEnlargeFaceAdd( cc, ws, blk ) ) return false;
        }
  }
  return true;
}

/* faces on the boundary of the old universe are shared by the adjacent boxes. It returns -1 if
 * inconsistent. */
static int _zCC3DEnlargeShareFace(zCC3D *cc, _zCC3DEnlargeWS *ws)
{
  int f, h, j, k, n, i, idx[3];

  for( f=0; f<ws->nf0; f++ ){
    if( zCC3DFace(cc,f)->cell[1] >= 0 ) continue;
    h = zCC3DFace(cc,f)->he[0];
    for( k=0; k<3; k++ ){ /* the side of the old universe on which the face lies */
      if( ( n = _zCC3DBoundCode( cc, _zCC3DHE(cc,h)->org, k ) ) == 0 ) continue;
      for( j=_zCC3DHE(cc,h)->next; j!=h; j=_zCC3DHE(cc,j)->next )
        if( _zCC3DBoundCode( cc, _zCC3DHE(cc,j)->org, k ) != n ) break;
      if( j == h ) break;
    }
    if( k == 3 ) return -1;
    idx[0] = idx[1] = idx[2] = 1;
    idx[k] = n == 1 ? 0 : 2;
    zCC3DFace(cc,f)->cell[1] = ws->cell[_zCC3DBoxID(idx[0],idx[1],idx[2])];
    i = _zCC3DHENum(cc);
    do{ /* side 1: mates in the reversed order */
      if( ( j = _zCC3DAddHalfEdge( cc, _zCC3DTarget( cc, h ), f, 1 ) ) < 0 ) return 0;
      _zCC3DSetMate( cc, j, h );
      h = _zCC3DHE(cc,h)->next;
    } while( h != zCC3DFace(cc,f)->he[0] );
    for( j=i; j<_zCC3DHENum(cc); j++ )
      _zCC3DLink( cc, j, _zCC3DHE(cc,_zCC3DHE(cc,_zCC3DHE(cc,j)->mate)->prev)->mate );
    zCC3DFace(cc,f)->he[1] = i;
  }
  return 1;
}

/* twins of half-edges in each box. */
static bool _zCC3DEnlargeTwin(zCC3D *cc, _zCC3DEnlargeWS *ws)
{
  int i, f, h, side;

  for( i=0; i<27; i++ ){
    if( ws->cell[i] < 0 ) continue;
    zArraySetSize( &ws->hes, 0 );
    for( f=0; f<zCC3DFaceNum(cc); f++ )
      for( side=0; side<2; side++ ){
        if( zCC3DFace(cc,f)->cell[side] != ws->cell[i] ) continue;
        h = zCC3DFace(cc,f)->he[side];
        do{
          if( !_zCC3DIndexPush( &ws->hes, h ) ) return false;
          h = _zCC3DHE(cc,h)->next;
        } while( h != zCC3DFace(cc,f)->he[side] );
      }
    if( !_zCC3DPairTwins( cc, &ws->hes ) ) return false;
    zCC3DCell(cc,ws->cell[i])->he = zIndexElemNC(&ws->hes,0);
  }
  return true;
}

/* enlarge the universe to include a box. */
static bool _zCC3DEnlargeUniverse(zCC3D *cc, const zAABox3D *box)
{
  _zCC3DEnlargeWS ws;
  int a, b, c, r;
  bool ret = false;

  ws.nf0 = zCC3DFaceNum(cc);
  ws.nb = NULL;
  zArrayInit( &ws.chain );
  zArrayInit( &ws.poly );
  zArrayInit( &ws.hes );
  _zCC3DEnlargeGrid( cc, box, &ws );
  if( !_zCC3DEnlargeNeighbor( cc, &ws ) ) goto TERMINATE;
  if( ( r = _zCC3DEnlargeChain( cc, &ws ) ) <= 0 ){
    if( r < 0 ) goto INCONSISTENT;
    goto TERMINATE;
  }
  if( !_zCC3DEnlargeGridCell( cc, &ws ) || !_zCC3DEnlargeFace( cc, &ws ) ) goto TERMINATE;
  if( ( r = _zCC3DEnlargeShareFace( cc, &ws ) ) <= 0 ){
    if( r < 0 ) goto INCONSISTENT;
    goto TERMINATE;
  }
  if( !_zCC3DEnlargeTwin( cc, &ws ) ) goto TERMINATE;
  /* the new universe */
  for( c=0; c<2; c++ )
    for( b=0; b<2; b++ )
      for( a=0; a<2; a++ )
        cc->_corner[a|b<<1|c<<2] = ws.gid[_zCC3DGridID(3*a,3*b,3*c)];
  _zCC3DSetUniverse( cc, &ws.uv );
  ret = true;
  goto TERMINATE;

 INCONSISTENT:
  ZRUNERROR( ZEO_ERR_CC3D_INCONSISTENT );
 TERMINATE:
  free( ws.nb );
  zArrayFree( &ws.chain );
  zArrayFree( &ws.poly );
  zArrayFree( &ws.hes );
  return ret;
}

/* cut the solid by a plane. */
zCC3D *zCC3DCutByPlane3D(zCC3D *cc, const zPlane3D *plane)
{
  int c, n, cf, ret;

  cc->_tag++;
  cc->_plane++;
  for( n=zCC3DCellNum(cc), c=0; c<n; c++ ){
    if( !zCC3DCell(cc,c)->solid ) continue;
    if( ( ret = _zCC3DSplit( cc, c, plane, cc->_tag, &cf ) ) < 0 ) return NULL;
    if( ret == 1 ) zCC3DCell(cc,c)->solid = false;
    if( ret == 2 ) zCC3DCell(cc,cf)->solid = false;
  }
  return cc;
}

/* merge a polyhedron to the solid. */
static zCC3D *_zCC3DMerge(zCC3D *cc, const zPH3D *ph, bool convex)
{
  zAABox3D box;
  int c;

  if( zPH3DAABB( ph, &box ) &&
      ( box.min.c.x < cc->universe.min.c.x || box.min.c.y < cc->universe.min.c.y || box.min.c.z < cc->universe.min.c.z ||
        box.max.c.x > cc->universe.max.c.x || box.max.c.y > cc->universe.max.c.y || box.max.c.z > cc->universe.max.c.z ) &&
      !_zCC3DEnlargeUniverse( cc, &box ) ) return NULL;
  if( !_zCC3DSplitPH3D( cc, ph, false, convex, NULL ) ) return NULL;
  for( c=0; c<zCC3DCellNum(cc); c++ )
    if( zCC3DCell(cc,c)->_cand ) zCC3DCell(cc,c)->solid = true;
  return cc;
}

zCC3D *zCC3DMergeConvex(zCC3D *cc, const zPH3D *ph)
{
  return _zCC3DMerge( cc, ph, true );
}

zCC3D *zCC3DMergeNonconvex(zCC3D *cc, const zPH3D *ph)
{
  return _zCC3DMerge( cc, ph, false );
}

zCC3D *zCC3DMerge(zCC3D *cc, const zPH3D *ph)
{
  bool convex;

  return _zCC3DPH3DCheck( ph, &convex ) ? _zCC3DMerge( cc, ph, convex ) : NULL;
}

/* subtract a polyhedron from the solid. */
static zCC3D *_zCC3DSubtract(zCC3D *cc, const zPH3D *ph, bool convex)
{
  int c;

  if( !_zCC3DSplitPH3D( cc, ph, true, convex, NULL ) ) return NULL;
  for( c=0; c<zCC3DCellNum(cc); c++ )
    if( zCC3DCell(cc,c)->_cand ) zCC3DCell(cc,c)->solid = false;
  return cc;
}

zCC3D *zCC3DSubtractConvex(zCC3D *cc, const zPH3D *ph)
{
  return _zCC3DSubtract( cc, ph, true );
}

zCC3D *zCC3DSubtractNonconvex(zCC3D *cc, const zPH3D *ph)
{
  return _zCC3DSubtract( cc, ph, false );
}

zCC3D *zCC3DSubtract(zCC3D *cc, const zPH3D *ph)
{
  bool convex;

  return _zCC3DPH3DCheck( ph, &convex ) ? _zCC3DSubtract( cc, ph, convex ) : NULL;
}

/* intersection of the solid and a polyhedron.
 * Since the intersection is in the intersection of the axis-aligned bounding boxes of the solid and
 * the polyhedron, the solid is cut by the planes of the box in advance, and only the faces of the
 * polyhedron in the box are used. The box is slightly enlarged, so that its planes do not coincide
 * with those of faces of the polyhedron, which would be left with the tags of the planes of the box.
 * A plane of the box is not used if the solid is inside of it. */
#define _ZEO_CC3D_REGION_MARGIN 1.0e-3
static zCC3D *_zCC3DIntersect(zCC3D *cc, const zPH3D *ph, bool convex)
{
  zAABox3D solidbox, phbox, region;
  zPlane3D plane[6];
  double d, margin;
  int c, k, side;
  bool hassolid = false;

  for( c=0; c<zCC3DCellNum(cc); c++ ){
    if( !zCC3DCell(cc,c)->solid ) continue;
    /* the bounding box of a cell might be larger than the cell, which is made tight */
    if( !_zCC3DUpdateCell( cc, c ) ) return NULL;
    if( !hassolid ){
      zAABox3DCopy( &zCC3DCell(cc,c)->aabb, &solidbox );
      hassolid = true;
    } else
      zAABox3DMerge( &solidbox, &zCC3DCell(cc,c)->aabb, &solidbox );
  }
  if( !hassolid || !zPH3DAABB( ph, &phbox ) ) /* empty solid or polyhedron */
    return _zCC3DSplitPH3D( cc, ph, true, convex, NULL ) ? cc : NULL;
  if( !zColChkAABox3D( &solidbox, &phbox, cc->tol ) ){ /* apart from each other */
    cc->_tag++;
    for( c=0; c<zCC3DCellNum(cc); c++ ) zCC3DCell(cc,c)->solid = false;
    return cc;
  }
  /* the intersection of the bounding boxes, which spans the gap between them if apart within the tolerance */
  for( k=0; k<3; k++ ){
    region.min.e[k] = zMax( solidbox.min.e[k], phbox.min.e[k] );
    region.max.e[k] = zMin( solidbox.max.e[k], phbox.max.e[k] );
    if( region.min.e[k] > region.max.e[k] ) zSwap( double, region.min.e[k], region.max.e[k] );
  }
  d = zMax3( zAABox3DDepth(&region), zAABox3DWidth(&region), zAABox3DHeight(&region) );
  margin = zMax( _ZEO_CC3D_REGION_MARGIN * d, 10 * cc->tol );
  for( k=0; k<3; k++ ){
    region.min.e[k] -= margin;
    region.max.e[k] += margin;
  }
  zAABox3DFaceToPlane3D6( &region, plane );
  for( k=0; k<3; k++ )
    for( side=0; side<2; side++ ){
      if( side == 0 ? region.min.e[k] <= solidbox.min.e[k] + cc->tol : region.max.e[k] >= solidbox.max.e[k] - cc->tol )
        continue; /* the solid is inside of the plane */
      if( !zCC3DCutByPlane3D( cc, &plane[2*k+side] ) ) return NULL;
    }
  if( !_zCC3DSplitPH3D( cc, ph, true, convex, &region ) ) return NULL;
  for( c=0; c<zCC3DCellNum(cc); c++ )
    if( zCC3DCell(cc,c)->solid && !zCC3DCell(cc,c)->_cand ) zCC3DCell(cc,c)->solid = false;
  return cc;
}

zCC3D *zCC3DIntersectConvex(zCC3D *cc, const zPH3D *ph)
{
  return _zCC3DIntersect( cc, ph, true );
}

zCC3D *zCC3DIntersectNonconvex(zCC3D *cc, const zPH3D *ph)
{
  return _zCC3DIntersect( cc, ph, false );
}

zCC3D *zCC3DIntersect(zCC3D *cc, const zPH3D *ph)
{
  bool convex;

  return _zCC3DPH3DCheck( ph, &convex ) ? _zCC3DIntersect( cc, ph, convex ) : NULL;
}

/* create a 3D cell complex from a polyhedron. */
static zCC3D *_zCC3DFromPH3D(zCC3D *cc, const zPH3D *ph, bool convex)
{
  zAABox3D box;
  double d;

  zCC3DInit( cc );
  if( !zPH3DAABB( ph, &box ) ){
    ZRUNERROR( ZEO_ERR_EMPTYSET );
    return NULL;
  }
  d = zMax3( box.max.c.x - box.min.c.x, box.max.c.y - box.min.c.y, box.max.c.z - box.min.c.z );
  box.min.c.x -= d; box.min.c.y -= d; box.min.c.z -= d;
  box.max.c.x += d; box.max.c.y += d; box.max.c.z += d;
  if( !zCC3DCreate( cc, &box ) ) return NULL;
  if( !_zCC3DMerge( cc, ph, convex ) ){
    zCC3DDestroy( cc );
    return NULL;
  }
  return cc;
}

zCC3D *zCC3DFromPH3DConvex(zCC3D *cc, const zPH3D *ph)
{
  return _zCC3DFromPH3D( cc, ph, true );
}

zCC3D *zCC3DFromPH3DNonconvex(zCC3D *cc, const zPH3D *ph)
{
  return _zCC3DFromPH3D( cc, ph, false );
}

zCC3D *zCC3DFromPH3D(zCC3D *cc, const zPH3D *ph)
{
  bool convex;

  zCC3DInit( cc );
  return _zCC3DPH3DCheck( ph, &convex ) ? _zCC3DFromPH3D( cc, ph, convex ) : NULL;
}

/* create a 3D cell complex whose solid is an axis-aligned box. */
zCC3D *zCC3DFromAABox3D(zCC3D *cc, const zAABox3D *box)
{
  zAABox3D universe;
  zPlane3D plane[6];
  double d;
  int k;

  zCC3DInit( cc );
  d = zMax3( box->max.c.x - box->min.c.x, box->max.c.y - box->min.c.y, box->max.c.z - box->min.c.z );
  if( !( d > 0 ) || box->min.c.x > box->max.c.x || box->min.c.y > box->max.c.y || box->min.c.z > box->max.c.z ){
    ZRUNERROR( ZEO_ERR_EMPTYSET );
    return NULL;
  }
  for( k=0; k<3; k++ ){
    universe.min.e[k] = box->min.e[k] - d;
    universe.max.e[k] = box->max.e[k] + d;
  }
  if( !zCC3DCreate( cc, &universe ) ) return NULL;
  zCC3DCell(cc,0)->solid = true;
  zAABox3DFaceToPlane3D6( box, plane );
  for( k=0; k<6; k++ )
    if( !zCC3DCutByPlane3D( cc, &plane[k] ) ){
      zCC3DDestroy( cc );
      return NULL;
    }
  return cc;
}

/* ********************************************************** */
/* conversion to a polyhedron
 * ********************************************************** */

/* area of a triangle (twice). */
static double _zCC3DTriArea(zCC3D *cc, int a, int b, int c)
{
  zVec3D e1, e2, n;

  zVec3DSub( &_zCC3DV(cc,b)->p, &_zCC3DV(cc,a)->p, &e1 );
  zVec3DSub( &_zCC3DV(cc,c)->p, &_zCC3DV(cc,a)->p, &e2 );
  zVec3DOuterProd( &e1, &e2, &n );
  return zVec3DNorm( &n );
}

/* hash set of undirected edges between vertices of the output polyhedron, which prevents a
 * diagonal of a polygon from duplicating another edge, so that the output is closed. */
typedef struct{
  unsigned long *key; /* 0 for an empty slot */
  int cap;
} _zCC3DEdgeSet;

static bool _zCC3DEdgeSetInit(_zCC3DEdgeSet *set, int num)
{
  for( set->cap=16; set->cap<2*num; set->cap*=2 );
  if( !( set->key = zAlloc( unsigned long, set->cap ) ) ){
    ZALLOCERROR();
    return false;
  }
  return true;
}

static unsigned long *_zCC3DEdgeSetFind(_zCC3DEdgeSet *set, int u, int v)
{
  unsigned long key;
  int i;

  if( u > v ) zSwap( int, u, v );
  key = ( (unsigned long)u << 32 | (unsigned long)v ) + 1;
  for( i=(int)( ( key * 0x9e3779b97f4a7c15UL ) >> 40 ) & ( set->cap - 1 ); set->key[i] != 0 && set->key[i] != key; i=( i + 1 ) & ( set->cap - 1 ) );
  return &set->key[i];
}

#define _zCC3DEdgeSetHas(set,u,v) ( *_zCC3DEdgeSetFind( set, u, v ) != 0 )

static void _zCC3DEdgeSetAdd(_zCC3DEdgeSet *set, int u, int v)
{
  unsigned long *p;

  p = _zCC3DEdgeSetFind( set, u, v );
  *p = ( (unsigned long)zMin(u,v) << 32 | (unsigned long)zMax(u,v) ) + 1;
}

/* divide a convex polygon into triangles by cutting the largest ear one by one. An ear that leaves only
 * collinear vertices is regarded as the smallest, so that degenerate triangles are not made. An ear whose
 * diagonal is already an edge is not cut. If no ear can be cut, the rest is divided by the centroid, which
 * is a new vertex identified by c. */
static int _zCC3DTriangulate(zCC3D *cc, int *poly, int n, int *tri, _zCC3DEdgeSet *set, int c, bool *usec)
{
  int i, imax, nt = 0;
  double area = 0, a, amax;

  *usec = false;
  for( i=2; i<n; i++ ) area += _zCC3DTriArea( cc, poly[0], poly[i-1], poly[i] );
  while( n > 3 ){
    for( imax=-1, amax=-1, i=0; i<n; i++ ){
      if( _zCC3DEdgeSetHas( set, poly[(i+n-1)%n], poly[(i+1)%n] ) ) continue;
      a = _zCC3DTriArea( cc, poly[(i+n-1)%n], poly[i], poly[(i+1)%n] );
      if( area - a <= zTOL * area ) a = 0;
      if( a > amax ){
        amax = a;
        imax = i;
      }
    }
    if( imax < 0 ){
      for( i=0; i<n; i++ ){
        tri[3*nt] = poly[i]; tri[3*nt+1] = poly[(i+1)%n]; tri[3*nt+2] = c;
        nt++;
      }
      *usec = true;
      return nt;
    }
    tri[3*nt  ] = poly[(imax+n-1)%n];
    tri[3*nt+1] = poly[imax];
    tri[3*nt+2] = poly[(imax+1)%n];
    nt++;
    area -= _zCC3DTriArea( cc, poly[(imax+n-1)%n], poly[imax], poly[(imax+1)%n] );
    _zCC3DEdgeSetAdd( set, poly[(imax+n-1)%n], poly[(imax+1)%n] );
    memmove( &poly[imax], &poly[imax+1], sizeof(int)*( n - imax - 1 ) );
    n--;
  }
  if( n == 3 ){
    tri[3*nt] = poly[0]; tri[3*nt+1] = poly[1]; tri[3*nt+2] = poly[2];
    nt++;
  }
  return nt;
}

#define _zCC3DCellIsSolid(cc,c) ( (c) >= 0 && zCC3DCell(cc,c)->solid )

/* side of a face on the boundary of the solid (-1 if not on the boundary). */
static int _zCC3DBoundarySide(const zCC3D *cc, int f)
{
  bool s0, s1;

  s0 = _zCC3DCellIsSolid( cc, zCC3DFace(cc,f)->cell[0] );
  s1 = _zCC3DCellIsSolid( cc, zCC3DFace(cc,f)->cell[1] );
  return s0 == s1 ? -1 : ( s0 ? 0 : 1 );
}

/* side of a face on the boundary of the solid to be selected, namely, whose tag is equal to a given
 * tag (except=false) or not (except=true). -1 if not selected. */
static int _zCC3DSelectSide(const zCC3D *cc, int f, int tag, bool except)
{
  if( ( zCC3DFace(cc,f)->tag == tag ) == except ) return -1;
  return _zCC3DBoundarySide( cc, f );
}

/* polygon of a side of a face. */
static bool _zCC3DFacePolygon(zCC3D *cc, int f, int s, zIndexStruct *poly)
{
  int h;

  h = zCC3DFace(cc,f)->he[s];
  for( zArraySetSize( poly, 0 ); ; ){
    if( !_zCC3DIndexPush( poly, _zCC3DHE(cc,h)->org ) ) return false;
    if( ( h = _zCC3DHE(cc,h)->next ) == zCC3DFace(cc,f)->he[s] ) break;
  }
  return true;
}

/* convert faces on the boundary of the solid selected by a tag to a polyhedron. */
static zPH3D *_zCC3DToPH3DByTag(zCC3D *cc, int tag, bool except, zPH3D *ph)
{
  zIndexStruct poly, tri, cent;
  _zCC3DEdgeSet set = { NULL, 0 };
  zVec3D p;
  int i, j, s, nv = 0, nt = 0, ne = 0, n, stamp;
  bool usec;

  zPH3DInit( ph );
  zArrayInit( &poly );
  zArrayInit( &tri );
  zArrayInit( &cent );
  /* edges of the boundary */
  for( i=0; i<zCC3DFaceNum(cc); i++ ){
    if( ( s = _zCC3DSelectSide( cc, i, tag, except ) ) < 0 ) continue;
    if( !_zCC3DFacePolygon( cc, i, s, &poly ) ) goto FAILURE;
    ne += 2 * zArraySize(&poly);
  }
  if( ne == 0 ) goto FAILURE;
  if( !_zCC3DEdgeSetInit( &set, ne ) ) goto FAILURE;
  for( i=0; i<zCC3DFaceNum(cc); i++ ){
    if( ( s = _zCC3DSelectSide( cc, i, tag, except ) ) < 0 ) continue;
    _zCC3DFacePolygon( cc, i, s, &poly );
    for( j=0; j<zArraySize(&poly); j++ ) _zCC3DEdgeSetAdd( &set, zIndexElemNC(&poly,j), zIndexElemNC(&poly,(j+1)%zArraySize(&poly)) );
  }
  /* triangles, where centroids of polygons are identified by zCC3DVertNum(cc) and the followings */
  for( i=0; i<zCC3DFaceNum(cc); i++ ){
    if( ( s = _zCC3DSelectSide( cc, i, tag, except ) ) < 0 ) continue;
    if( !_zCC3DFacePolygon( cc, i, s, &poly ) ) goto FAILURE;
    if( zArraySize(&poly) < 3 ) continue;
    zArrayExpand( &tri, int, 3*( nt + zArraySize(&poly) ) );
    if( zArraySize(&tri) != 3*( nt + zArraySize(&poly) ) ) goto FAILURE;
    nt += _zCC3DTriangulate( cc, zArrayBuf(&poly), zArraySize(&poly), zArrayBuf(&tri)+3*nt, &set, zCC3DVertNum(cc) + zArraySize(&cent), &usec );
    if( usec && !_zCC3DIndexPush( &cent, i ) ) goto FAILURE;
  }
  if( nt == 0 ) goto FAILURE;
  stamp = ++cc->_stamp;
  for( i=0; i<3*nt; i++ )
    if( zIndexElemNC(&tri,i) < zCC3DVertNum(cc) && _zCC3DV(cc,zIndexElemNC(&tri,i))->_visit != stamp ){
      _zCC3DV(cc,zIndexElemNC(&tri,i))->_visit = stamp;
      _zCC3DV(cc,zIndexElemNC(&tri,i))->_side = nv++; /* temporarily used as an identifier */
    }
  if( !zPH3DAlloc( ph, nv + zArraySize(&cent), nt ) ) goto FAILURE;
  for( i=0; i<3*nt; i++ )
    if( zIndexElemNC(&tri,i) < zCC3DVertNum(cc) )
      zVec3DCopy( &_zCC3DV(cc,zIndexElemNC(&tri,i))->p, zPH3DVert(ph,_zCC3DV(cc,zIndexElemNC(&tri,i))->_side) );
  for( i=0; i<zArraySize(&cent); i++ ){
    _zCC3DFacePolygon( cc, zIndexElemNC(&cent,i), _zCC3DBoundarySide( cc, zIndexElemNC(&cent,i) ), &poly );
    zVec3DZero( &p );
    for( j=0; j<zArraySize(&poly); j++ ) zVec3DAddDRC( &p, &_zCC3DV(cc,zIndexElemNC(&poly,j))->p );
    zVec3DDiv( &p, zArraySize(&poly), zPH3DVert(ph,nv+i) );
  }
  for( i=0; i<nt; i++ ){
    for( j=0; j<3; j++ ){
      n = zIndexElemNC(&tri,3*i+j);
      n = n < zCC3DVertNum(cc) ? _zCC3DV(cc,n)->_side : nv + n - zCC3DVertNum(cc);
      zTri3DSetVert( zPH3DFace(ph,i), j, zPH3DVert(ph,n) );
    }
    zTri3DCalcNorm( zPH3DFace(ph,i) );
  }
  for( i=0; i<3*nt; i++ )
    if( zIndexElemNC(&tri,i) < zCC3DVertNum(cc) ) _zCC3DV(cc,zIndexElemNC(&tri,i))->_stamp = 0; /* reset stamps of sides */
  free( set.key );
  zArrayFree( &poly );
  zArrayFree( &tri );
  zArrayFree( &cent );
  return ph;

 FAILURE:
  free( set.key );
  zArrayFree( &poly );
  zArrayFree( &tri );
  zArrayFree( &cent );
  zPH3DDestroy( ph );
  return NULL;
}

/* convert a 3D cell complex to a polyhedron. */
zPH3D *zCC3DToPH3D(zCC3D *cc, zPH3D *ph)
{
  return _zCC3DToPH3DByTag( cc, -1, true, ph ); /* all faces, since tags are not negative */
}

/* cut the solid by a polyhedron, and convert the rest of the boundary of the solid to a polyhedron. */
static zPH3D *_zCC3DCut(zCC3D *cc, const zPH3D *ph, bool convex, zPH3D *cut)
{
  zPH3DInit( cut );
  if( !_zCC3DSubtract( cc, ph, convex ) ) return NULL;
  /* faces except those made by the subtraction */
  return _zCC3DToPH3DByTag( cc, cc->_tag, true, cut );
}

zPH3D *zCC3DCutConvex(zCC3D *cc, const zPH3D *ph, zPH3D *cut)
{
  return _zCC3DCut( cc, ph, true, cut );
}

zPH3D *zCC3DCutNonconvex(zCC3D *cc, const zPH3D *ph, zPH3D *cut)
{
  return _zCC3DCut( cc, ph, false, cut );
}

zPH3D *zCC3DCut(zCC3D *cc, const zPH3D *ph, zPH3D *cut)
{
  bool convex;

  if( !_zCC3DPH3DCheck( ph, &convex ) ){
    zPH3DInit( cut );
    return NULL;
  }
  return _zCC3DCut( cc, ph, convex, cut );
}

/* volume and first moment of the solid about a reference point, which are integrated over cones
 * from the reference point to the faces on the boundary of the solid. A side of a face is oriented
 * outward from the cell on that side. */
static double _zCC3DVolumeMoment(const zCC3D *cc, const zVec3D *ref, zVec3D *moment)
{
  zVec3D e0, e1, e2, n;
  double v, vol = 0;
  int f, s, h0, h1, h2;

  zVec3DZero( moment );
  for( f=0; f<zCC3DFaceNum(cc); f++ ){
    if( ( s = _zCC3DBoundarySide( cc, f ) ) < 0 ) continue;
    h0 = zCC3DFace(cc,f)->he[s];
    zVec3DSub( &_zCC3DV(cc,_zCC3DHE(cc,h0)->org)->p, ref, &e0 );
    for( h1=_zCC3DHE(cc,h0)->next; ( h2 = _zCC3DHE(cc,h1)->next ) != h0; h1=h2 ){
      zVec3DSub( &_zCC3DV(cc,_zCC3DHE(cc,h1)->org)->p, ref, &e1 );
      zVec3DSub( &_zCC3DV(cc,_zCC3DHE(cc,h2)->org)->p, ref, &e2 );
      zVec3DOuterProd( &e1, &e2, &n );
      vol += ( v = zVec3DInnerProd( &e0, &n ) / 6 );
      /* the barycenter of a cone relative to the reference point is (e0+e1+e2)/4 */
      zVec3DAdd( &e0, &e1, &n );
      zVec3DAddDRC( &n, &e2 );
      zVec3DCatDRC( moment, 0.25*v, &n );
    }
  }
  return vol;
}

/* volume of the solid. */
double zCC3DVolume(const zCC3D *cc)
{
  zVec3D ref, moment;

  zAABox3DCenter( &cc->universe, &ref );
  return _zCC3DVolumeMoment( cc, &ref, &moment );
}

/* barycenter of the solid. */
zVec3D *zCC3DBarycenter(const zCC3D *cc, zVec3D *c)
{
  zVec3D ref, moment;
  double vol;

  zAABox3DCenter( &cc->universe, &ref );
  if( ( vol = _zCC3DVolumeMoment( cc, &ref, &moment ) ) <= 0 ){
    zVec3DZero( c );
    return NULL;
  }
  zVec3DDivDRC( &moment, vol );
  return zVec3DAdd( &ref, &moment, c );
}

/* area normal vector of the faces on the boundary of the solid made by the last operation. */
zVec3D *zCC3DAreaNormalVec(const zCC3D *cc, zVec3D *norm)
{
  zVec3D e1, e2, n;
  const zVec3D *p0;
  int f, s, h0, h1, h2;
  bool found = false;

  zVec3DZero( norm );
  for( f=0; f<zCC3DFaceNum(cc); f++ ){
    if( ( s = _zCC3DSelectSide( cc, f, cc->_tag, false ) ) < 0 ) continue;
    found = true;
    h0 = zCC3DFace(cc,f)->he[s];
    p0 = &_zCC3DV(cc,_zCC3DHE(cc,h0)->org)->p;
    for( h1=_zCC3DHE(cc,h0)->next; ( h2 = _zCC3DHE(cc,h1)->next ) != h0; h1=h2 ){
      zVec3DSub( &_zCC3DV(cc,_zCC3DHE(cc,h1)->org)->p, p0, &e1 );
      zVec3DSub( &_zCC3DV(cc,_zCC3DHE(cc,h2)->org)->p, p0, &e2 );
      zVec3DOuterProd( &e1, &e2, &n );
      zVec3DAddDRC( norm, &n );
    }
  }
  zVec3DMulDRC( norm, 0.5 );
  return found ? norm : NULL;
}

/* ********************************************************** */
/* consistency check
 * ********************************************************** */

/* check the consistency of a 3D cell complex. */
bool zCC3DCheck(zCC3D *cc)
{
  zIndexStruct queue;
  zCC3DHalfEdge *h;
  int c, i, g, nv, nf, visit, vstamp, fstamp, *fmark = NULL;
  bool ret = false;

  zArrayInit( &queue );
  if( !( fmark = zAlloc( int, zCC3DFaceNum(cc)+1 ) ) ){
    ZALLOCERROR();
    return false;
  }
  for( c=0; c<zCC3DCellNum(cc); c++ ){
    if( zCC3DCell(cc,c)->he < 0 || zCC3DCell(cc,c)->he >= _zCC3DHENum(cc) ) goto TERMINATE;
    visit = ++cc->_stamp;
    vstamp = ++cc->_stamp;
    fstamp = c + 1;
    zArraySetSize( &queue, 0 );
    _zCC3DHE(cc,zCC3DCell(cc,c)->he)->_aux = visit;
    if( !_zCC3DIndexPush( &queue, zCC3DCell(cc,c)->he ) ) goto TERMINATE;
    for( nv=nf=0, i=0; i<zArraySize(&queue); i++ ){
      h = _zCC3DHE(cc,zIndexElemNC(&queue,i));
      if( h->next < 0 || h->prev < 0 || h->twin < 0 ) goto TERMINATE;
      if( _zCC3DHE(cc,h->next)->prev != zIndexElemNC(&queue,i) || _zCC3DHE(cc,h->prev)->next != zIndexElemNC(&queue,i) ) goto TERMINATE;
      if( _zCC3DHE(cc,h->twin)->twin != zIndexElemNC(&queue,i) ) goto TERMINATE;
      if( _zCC3DHE(cc,h->twin)->org != _zCC3DHE(cc,h->next)->org || h->org == _zCC3DHE(cc,h->next)->org ) goto TERMINATE;
      if( _zCC3DHE(cc,h->next)->face != h->face || _zCC3DHE(cc,h->next)->side != h->side ) goto TERMINATE;
      if( zCC3DFace(cc,h->face)->cell[h->side] != c ) goto TERMINATE;
      if( h->mate >= 0 ){
        if( _zCC3DHE(cc,h->mate)->mate != zIndexElemNC(&queue,i) || _zCC3DHE(cc,h->mate)->face != h->face ||
            _zCC3DHE(cc,h->mate)->side == h->side || _zCC3DHE(cc,h->mate)->org != _zCC3DHE(cc,h->next)->org ) goto TERMINATE;
      } else
      if( zCC3DFace(cc,h->face)->cell[1-h->side] >= 0 ) goto TERMINATE;
      if( _zCC3DV(cc,h->org)->_visit != vstamp ){
        _zCC3DV(cc,h->org)->_visit = vstamp;
        nv++;
      }
      if( fmark[h->face] != fstamp ){
        fmark[h->face] = fstamp;
        nf++;
      }
      for( g=h->next; ; ){
        if( _zCC3DHE(cc,g)->_aux != visit ){
          _zCC3DHE(cc,g)->_aux = visit;
          if( !_zCC3DIndexPush( &queue, g ) ) goto TERMINATE;
        }
        if( g == h->twin ) break;
        g = h->twin;
      }
      h = _zCC3DHE(cc,zIndexElemNC(&queue,i));
    }
    if( nv - zArraySize(&queue)/2 + nf != 2 ) goto TERMINATE; /* Euler's formula */
  }
  for( i=0; i<zCC3DFaceNum(cc); i++ )
    for( c=0; c<2; c++ )
      if( ( zCC3DFace(cc,i)->cell[c] >= 0 ) != ( zCC3DFace(cc,i)->he[c] >= 0 ) ||
          ( zCC3DFace(cc,i)->he[c] >= 0 && ( _zCC3DHE(cc,zCC3DFace(cc,i)->he[c])->face != i || _zCC3DHE(cc,zCC3DFace(cc,i)->he[c])->side != c ) ) )
        goto TERMINATE;
  ret = true;
 TERMINATE:
  free( fmark );
  zArrayFree( &queue );
  return ret;
}

/* ********************************************************** */
/* convex decomposition of a polyhedron
 * ********************************************************** */

/* Algorithm:
 * The polyhedron is represented by solid cells of a cell complex, which are convex and exactly fill
 * it. A part is a set of connected cells. It is divided by a plane recursively until it is convex,
 * namely, the volume of its convex hull is equal to its own volume. Then, adjacent parts are merged
 * as long as the union of them is convex.
 *
 * The planes are chosen among the extensions of the two faces adjacent to a reflex edge and the
 * bisector of them, all of which resolve the edge (B. Chazelle, 1984). The best one is that which
 * minimizes the sum of the volumes of the convex hulls of the resultant parts and a penalty proportional
 * to the number of reflex edges left after the cut. The latter is necessary to prefer a plane that resolves
 * many edges at once, for example, the radial planes of a torus. They are evaluated without actually
 * cutting cells. Since the number of the planes is finite and a plane does not cross the parts
 * already divided by it, the division terminates. If no plane divides a non-convex part, for example,
 * due to an edge shared by more than two faces, it is separated into cells.
 *
 * For approximate decomposition, a part is not divided if its concavity, namely, the Hausdorff distance
 * between the surfaces of the part and its convex hull is within the tolerance. The maximum distance from
 * the former to the latter is found at vertices, and that in the opposite direction at points sampled on
 * the convex hull. Both are necessary, since a thin bowl, for example, has vertices only near its convex
 * hull. A face of the convex hull apart from the surface of the part is called a bridge. Cuts across
 * bridges are preferred, since the sum of the volumes of the convex hulls hardly decreases by the first
 * cut of a hollow shape. Planes perpendicular to the axes are also evaluated for shapes with only gentle
 * concavity. Then, adjacent parts are merged as long as the concavity of the union is within the tolerance.
 */

/* maximum number of planes that resolve reflex edges to be evaluated for each part in exact and approximate
 * decomposition. */
#define _ZEO_PH3D_DECOMP_PLANE_NUM        64
#define _ZEO_PH3D_DECOMP_PLANE_NUM_APPROX 16

/* weight of the bisector of a reflex edge with respect to the extensions of the adjacent faces, which are
 * preferred if they are even. */
#define _ZEO_PH3D_DECOMP_BISECT_WEIGHT 0.5

/* tolerance to regard costs of planes as equal, which prevents rounding errors from affecting the choice. */
#define _ZEO_PH3D_DECOMP_COST_RTOL 1.0e-10

/* tolerance of the thickness between a part and its convex hull with respect to that of the cell
 * complex. */
#define _ZEO_PH3D_DECOMP_RTOL 10

/* tolerance to remove redundant vertices of the resultant polyhedra with respect to that of concavity. */
#define _ZEO_PH3D_DECOMP_SIMPLIFY_RATIO 1.0e-3

/* minimum tolerance to remove redundant vertices with respect to that of the cell complex, which is for
 * those almost identical due to rounding errors, and is used in exact decomposition. */
#define _ZEO_PH3D_DECOMP_SIMPLIFY_RTOL 1000

/* number of planes perpendicular to each axis to be evaluated in approximate decomposition. */
#define _ZEO_PH3D_DECOMP_AXIS_NUM 11

/* weight of the penalty for planes that neither cross bridges nor resolve many reflex edges with respect to
 * the volume of the convex hull. */
#define _ZEO_PH3D_DECOMP_PENALTY_WEIGHT 0.1

/* weight of the penalty for reflex edges left after a cut with respect to the volume of the convex hull. */
#define _ZEO_PH3D_DECOMP_REMAIN_WEIGHT 0.3

/* gain of the ratio of reflex edges resolved by a plane. A plane that resolves the inverse of it of all the
 * edges in length is not penalized. */
#define _ZEO_PH3D_DECOMP_RESOLVE_GAIN 2

/* minimum ratio of the gap of a bridge to the tolerance of concavity. */
#define _ZEO_PH3D_DECOMP_BRIDGE_GAP 0.2

/* standard number of points sampled on a convex hull */
#define _ZEO_PH3D_DECOMP_SAMPLE_NUM 400

/* a candidate of the cutting plane */
typedef struct{
  zVec3D p;      /* a point on the plane */
  zVec3D norm;   /* normal vector */
  double d;      /* signed distance from the center of the polyhedron along the normal vector */
  double weight; /* weighted sum of the lengths of reflex edges resolved by the plane in the current part */
  double cost;   /* sum of the volumes of the convex hulls after the cut and the penalties */
} _zPH3DDecompPlane;

/* a reflex edge */
typedef struct{
  zVec3D v[2];
  int plane[3]; /* planes that resolve the edge */
} _zPH3DDecompEdge;

/* a part, namely, a set of cells */
typedef struct{
  zIndexStruct cell; /* cells */
  zIndexStruct edge; /* reflex edges to be resolved */
  zPH3D hull;        /* convex hull */
  double vol;        /* volume of the cells */
  double lim;        /* tolerance of the difference of the volumes of the convex hull and the cells */
} _zPH3DDecompPart;

/* a pair of adjacent parts */
typedef struct{
  int i, j;
  double conc; /* concavity of the union of the parts, which is HUGE_VAL if they cannot be merged */
  double vol;  /* volume of the union */
} _zPH3DDecompPair;

/* a triangle on the boundary of the current part with its bounding ball */
typedef struct{
  zVec3D v[3];
  zVec3D center;
  double radius;
} _zPH3DDecompTri;

/* an edge of a face of the convex hull that bridges over a gap */
typedef struct{
  zVec3D v[2];
  double weight; /* gap multiplied by the length of the edge */
} _zPH3DDecompBridge;

ZEDA_DEF_ARRAY_CLASS( _zPH3DDecompPlaneArray, _zPH3DDecompPlane );
ZEDA_DEF_ARRAY_CLASS( _zPH3DDecompEdgeArray, _zPH3DDecompEdge );
ZEDA_DEF_ARRAY_CLASS( _zPH3DDecompPartArray, _zPH3DDecompPart );
ZEDA_DEF_ARRAY_CLASS( _zPH3DDecompPairArray, _zPH3DDecompPair );
ZEDA_DEF_ARRAY_CLASS( _zPH3DDecompTriArray, _zPH3DDecompTri );
ZEDA_DEF_ARRAY_CLASS( _zPH3DDecompBridgeArray, _zPH3DDecompBridge );

/* the current part in the form for fast evaluation of cuts. Vertices and cells are renumbered in it. */
typedef struct{
  int cellnum;          /* number of cells */
  zVec3DArray vert;     /* vertices */
  zIndexStruct org;     /* original identifiers of vertices */
  zIndexStruct cvhead;  /* heads of the vertices of cells in cv */
  zIndexStruct cv;      /* vertices of cells */
  zIndexStruct cehead;  /* heads of the edges of cells in ce */
  zIndexStruct ce;      /* pairs of vertices of edges of cells on the boundary of the part */
  zIndexStruct wall;    /* walls between cells: a pair of cells, the number of vertices, vertices ... */
  zIndexStruct bound;   /* flags of vertices on the boundary of the part */
  zIndexStruct tri;     /* triplets of vertices of triangles on the boundary of the part */
  double vol;           /* volume */
} _zPH3DDecompMesh;

/* workspace of decomposition */
typedef struct{
  zCC3D cc;
  zVec3D center;                 /* center of the polyhedron */
  double conc;                   /* tolerance of concavity, which is zero for exact decomposition */
  _zPH3DDecompPlaneArray plane;  /* planes to resolve reflex edges */
  _zPH3DDecompEdgeArray edge;    /* reflex edges */
  _zPH3DDecompPartArray stack;   /* parts to be processed */
  _zPH3DDecompPartArray part;    /* convex parts */
  _zPH3DDecompMesh mesh;
  zIndexStruct vmap;             /* identifiers in the current part of vertices (-1 if not in it) */
  zIndexStruct cmap;             /* identifiers in the current part of cells (-1 if not in it) */
  zIndexStruct queue;            /* half-edges to be visited */
  zIndexStruct cand;             /* candidates of the cutting plane */
  zIndexStruct uf;               /* disjoint sets of cells on both sides of a plane */
  zIndexStruct next;             /* linked lists of cells of connected components */
  zIndexStruct mark;             /* marks of vertices */
  zIndexStruct flag;             /* flags of parts or identifiers of faces */
  zIndexStruct cell;             /* cells of the union of a pair of parts */
  _zPH3DDecompTriArray tri;      /* triangles on the boundary of the current part */
  int trilast;                   /* the last triangle found to be the closest to a point */
  _zPH3DDecompBridgeArray bridge;
  zVec3DArray point;             /* points of which the convex hull is computed */
  double *dist;                  /* signed distances of vertices from a plane */
  int distnum;
} _zPH3DDecompWS;

/* ********************************************************** */
/* convex decomposition: memory management
 * ********************************************************** */

/* push a 3D vector to an array. */
static bool _zPH3DDecompPushVec(zVec3DArray *array, const zVec3D *v)
{
  zVec3D *cp;

  if( zArraySize(array) < zArrayCapacity(array) ){
    zArraySetSize( array, zArraySize(array)+1 );
    cp = zArrayHead(array);
  } else{
    _zCC3DArrayPush( array, zVec3D, cp );
    if( !cp ) return false;
  }
  zVec3DCopy( v, cp );
  return true;
}

/* set the size of an array of integers and fill it with a value. */
static bool _zPH3DDecompFill(zIndexStruct *array, int size, int val)
{
  int i;

  zArrayExpand( array, int, size );
  if( zArraySize(array) != size ) return false;
  for( i=0; i<size; i++ ) zIndexSetElemNC( array, i, val );
  return true;
}

/* extend an array of integers up to a size, where the new ones are filled with -1. */
static bool _zPH3DDecompExtend(zIndexStruct *array, int size)
{
  while( zArraySize(array) < size )
    if( !_zCC3DIndexPush( array, -1 ) ) return false;
  return true;
}

/* free a part. */
static void _zPH3DDecompPartFree(_zPH3DDecompPart *part)
{
  zArrayFree( &part->cell );
  zArrayFree( &part->edge );
  zPH3DDestroy( &part->hull );
}

/* push an empty part to an array. */
static _zPH3DDecompPart *_zPH3DDecompPartPush(_zPH3DDecompPartArray *array)
{
  _zPH3DDecompPart *part;

  _zCC3DArrayPush( array, _zPH3DDecompPart, part );
  if( !part ) return NULL;
  zArrayInit( &part->cell );
  zArrayInit( &part->edge );
  zPH3DInit( &part->hull );
  part->vol = part->lim = 0;
  return part;
}

/* free an array of parts. */
static void _zPH3DDecompPartArrayFree(_zPH3DDecompPartArray *array)
{
  int i;

  for( i=0; i<zArraySize(array); i++ )
    _zPH3DDecompPartFree( zArrayElemNC(array,i) );
  zArrayFree( array );
}

/* initialize a workspace. */
static void _zPH3DDecompWSInit(_zPH3DDecompWS *ws)
{
  zCC3DInit( &ws->cc );
  zVec3DZero( &ws->center );
  ws->conc = 0;
  zArrayInit( &ws->plane );
  zArrayInit( &ws->edge );
  zArrayInit( &ws->stack );
  zArrayInit( &ws->part );
  ws->mesh.cellnum = 0;
  zArrayInit( &ws->mesh.vert );
  zArrayInit( &ws->mesh.org );
  zArrayInit( &ws->mesh.cvhead );
  zArrayInit( &ws->mesh.cv );
  zArrayInit( &ws->mesh.cehead );
  zArrayInit( &ws->mesh.ce );
  zArrayInit( &ws->mesh.wall );
  zArrayInit( &ws->mesh.bound );
  zArrayInit( &ws->mesh.tri );
  ws->mesh.vol = 0;
  zArrayInit( &ws->vmap );
  zArrayInit( &ws->cmap );
  zArrayInit( &ws->queue );
  zArrayInit( &ws->cand );
  zArrayInit( &ws->uf );
  zArrayInit( &ws->next );
  zArrayInit( &ws->mark );
  zArrayInit( &ws->flag );
  zArrayInit( &ws->cell );
  zArrayInit( &ws->tri );
  ws->trilast = 0;
  zArrayInit( &ws->bridge );
  zArrayInit( &ws->point );
  ws->dist = NULL;
  ws->distnum = 0;
}

/* destroy a workspace. */
static void _zPH3DDecompWSDestroy(_zPH3DDecompWS *ws)
{
  zCC3DDestroy( &ws->cc );
  zArrayFree( &ws->plane );
  zArrayFree( &ws->edge );
  _zPH3DDecompPartArrayFree( &ws->stack );
  _zPH3DDecompPartArrayFree( &ws->part );
  zArrayFree( &ws->mesh.vert );
  zArrayFree( &ws->mesh.org );
  zArrayFree( &ws->mesh.cvhead );
  zArrayFree( &ws->mesh.cv );
  zArrayFree( &ws->mesh.cehead );
  zArrayFree( &ws->mesh.ce );
  zArrayFree( &ws->mesh.wall );
  zArrayFree( &ws->mesh.bound );
  zArrayFree( &ws->mesh.tri );
  zArrayFree( &ws->vmap );
  zArrayFree( &ws->cmap );
  zArrayFree( &ws->queue );
  zArrayFree( &ws->cand );
  zArrayFree( &ws->uf );
  zArrayFree( &ws->next );
  zArrayFree( &ws->mark );
  zArrayFree( &ws->flag );
  zArrayFree( &ws->cell );
  zArrayFree( &ws->tri );
  zArrayFree( &ws->bridge );
  zArrayFree( &ws->point );
  zFree( ws->dist );
}

/* ********************************************************** */
/* convex decomposition: reflex edges and planes to resolve them
 * ********************************************************** */

/* an edge of a face of the polyhedron */
typedef struct{
  int v[2]; /* vertices in ascending order */
  int face; /* face */
  int id;   /* identifier of the edge in the face */
  int opp;  /* the opposite vertex of the face */
  int dir;  /* 0 if the edge runs from v[0] to v[1] in the face, or 1 otherwise */
} _zPH3DDecompFaceEdge;

/* compare edges of faces, where those between the same vertices are aligned. */
static int _zPH3DDecompFaceEdgeCmp(const void *p1, const void *p2)
{
  const _zPH3DDecompFaceEdge *e1 = (const _zPH3DDecompFaceEdge *)p1;
  const _zPH3DDecompFaceEdge *e2 = (const _zPH3DDecompFaceEdge *)p2;

  if( e1->v[0] != e2->v[0] ) return e1->v[0] < e2->v[0] ? -1 : 1;
  if( e1->v[1] != e2->v[1] ) return e1->v[1] < e2->v[1] ? -1 : 1;
  return e1->dir - e2->dir;
}

/* add a plane, where the normal vector is directed so that the first component that is not tiny is
 * positive. */
static bool _zPH3DDecompAddPlane(_zPH3DDecompWS *ws, const zVec3D *p, const zVec3D *norm)
{
  _zPH3DDecompPlane *plane;
  zVec3D d;
  int k;

  _zCC3DArrayPush( &ws->plane, _zPH3DDecompPlane, plane );
  if( !plane ) return false;
  zVec3DCopy( p, &plane->p );
  zVec3DCopy( norm, &plane->norm );
  for( k=0; k<2 && fabs(norm->e[k]) < zTOL; k++ );
  if( norm->e[k] < 0 ) zVec3DRevDRC( &plane->norm );
  zVec3DSub( p, &ws->center, &d );
  plane->d = zVec3DInnerProd( &plane->norm, &d );
  plane->weight = plane->cost = 0;
  return true;
}

/* add a reflex edge between two faces and planes to resolve it. */
static bool _zPH3DDecompAddEdge(_zPH3DDecompWS *ws, const zVec3D *v0, const zVec3D *v1, const zTri3D *f0, const zTri3D *f1)
{
  _zPH3DDecompEdge *edge;
  zVec3D norm;
  int k;

  _zCC3DArrayPush( &ws->edge, _zPH3DDecompEdge, edge );
  if( !edge ) return false;
  zVec3DCopy( v0, &edge->v[0] );
  zVec3DCopy( v1, &edge->v[1] );
  for( k=0; k<3; k++ ) edge->plane[k] = zArraySize(&ws->plane) + k;
  zVec3DSub( zTri3DNorm(f0), zTri3DNorm(f1), &norm );
  zVec3DNormalizeNCDRC( &norm );
  return _zPH3DDecompAddPlane( ws, v0, zTri3DNorm(f0) ) &&
         _zPH3DDecompAddPlane( ws, v0, zTri3DNorm(f1) ) &&
         _zPH3DDecompAddPlane( ws, v0, &norm );
}

/* index of the edge of a face paired with the i-th edge in a sorted array, or -1 if the edge is not shared
 * by exactly two faces. */
static int _zPH3DDecompFaceEdgePair(const _zPH3DDecompFaceEdge *fe, int n, int i)
{
  int i0, i1;

  for( i0=i; i0>0 && fe[i0-1].v[0] == fe[i].v[0] && fe[i0-1].v[1] == fe[i].v[1]; i0-- );
  for( i1=i+1; i1<n && fe[i1].v[0] == fe[i].v[0] && fe[i1].v[1] == fe[i].v[1]; i1++ );
  return i1 - i0 == 2 ? ( i == i0 ? i0 + 1 : i0 ) : -1;
}

/* find reflex edges between a face f0 and the others across a segment ( v0, v1 ) on the i-th edge in a
 * sorted array, where map is the array of indices from an edge of a face to it. If the opposite face is
 * degenerate, namely, the vertices of it are collinear, the faces across it are found recursively, since
 * it does not have a valid normal vector. */
static bool _zPH3DDecompFindEdgeAcross(_zPH3DDecompWS *ws, const zPH3D *ph, const _zPH3DDecompFaceEdge *fe, const int *map, int f0, int i, const zVec3D *v0, const zVec3D *v1, int depth)
{
  const zTri3D *t0, *t1;
  zVec3D e, d, p0, p1;
  double l, s0, s1;
  int j, k;

  if( ( i = _zPH3DDecompFaceEdgePair( fe, 3*zPH3DFaceNum(ph), i ) ) < 0 ) return true;
  t0 = zPH3DFace(ph,f0);
  t1 = zPH3DFace(ph,fe[i].face);
  if( !zTri3DIsDegenerate( t1, ws->cc.tol ) ){
    if( f0 > fe[i].face ) return true; /* found from the opposite side */
    zVec3DSub( zPH3DVert(ph,fe[i].opp), v0, &d );
    return zVec3DInnerProd( zTri3DNorm(t0), &d ) <= ws->cc.tol || _zPH3DDecompAddEdge( ws, v0, v1, t0, t1 );
  }
  if( depth >= zPH3DFaceNum(ph) ) return true;
  zVec3DSub( v1, v0, &e );
  if( ( l = zVec3DNorm( &e ) ) <= ws->cc.tol ) return true;
  zVec3DDivDRC( &e, l );
  for( k=0; k<3; k++ ){
    if( ( j = map[3*fe[i].face+k] ) == i ) continue;
    /* the common part of the segment and another edge of the degenerate face */
    zVec3DSub( zPH3DVert(ph,fe[j].v[0]), v0, &d );
    s0 = zVec3DInnerProd( &e, &d );
    zVec3DSub( zPH3DVert(ph,fe[j].v[1]), v0, &d );
    s1 = zVec3DInnerProd( &e, &d );
    if( s0 > s1 ) zSwap( double, s0, s1 );
    s0 = zMax( s0, 0 );
    s1 = zMin( s1, l );
    if( s1 - s0 <= ws->cc.tol ) continue;
    zVec3DCat( v0, s0, &e, &p0 );
    zVec3DCat( v0, s1, &e, &p1 );
    if( !_zPH3DDecompFindEdgeAcross( ws, ph, fe, map, f0, j, &p0, &p1, depth+1 ) ) return false;
  }
  return true;
}

/* find reflex edges of a polyhedron. */
static bool _zPH3DDecompFindEdge(_zPH3DDecompWS *ws, const zPH3D *ph)
{
  _zPH3DDecompFaceEdge *fe, *e;
  int i, j, n, a, b, *map;
  bool ret = false;

  n = 3 * zPH3DFaceNum(ph);
  fe = zAlloc( _zPH3DDecompFaceEdge, n );
  map = zAlloc( int, n );
  if( !fe || !map ){
    ZALLOCERROR();
    goto TERMINATE;
  }
  for( e=fe, i=0; i<zPH3DFaceNum(ph); i++ )
    for( j=0; j<3; j++, e++ ){
      a = zPH3DFaceVert(ph,i,j) - zPH3DVertBuf(ph);
      b = zPH3DFaceVert(ph,i,(j+1)%3) - zPH3DVertBuf(ph);
      e->v[0] = zMin( a, b );
      e->v[1] = zMax( a, b );
      e->dir = a < b ? 0 : 1;
      e->face = i;
      e->id = j;
      e->opp = zPH3DFaceVert(ph,i,(j+2)%3) - zPH3DVertBuf(ph);
    }
  qsort( fe, n, sizeof(_zPH3DDecompFaceEdge), _zPH3DDecompFaceEdgeCmp );
  for( i=0; i<n; i++ ) map[3*fe[i].face+fe[i].id] = i;
  for( i=0; i<n; i++ ){
    if( zTri3DIsDegenerate( zPH3DFace(ph,fe[i].face), ws->cc.tol ) ) continue;
    if( !_zPH3DDecompFindEdgeAcross( ws, ph, fe, map, fe[i].face, i, zPH3DVert(ph,fe[i].v[0]), zPH3DVert(ph,fe[i].v[1]), 0 ) ) goto TERMINATE;
  }
  ret = true;
 TERMINATE:
  zFree( fe );
  zFree( map );
  return ret;
}

/* an index of a plane sorted by the distance from the center */
typedef struct{
  double d;
  int id;
} _zPH3DDecompPlaneOrder;

static int _zPH3DDecompPlaneOrderCmp(const void *p1, const void *p2)
{
  const _zPH3DDecompPlaneOrder *o1 = (const _zPH3DDecompPlaneOrder *)p1;
  const _zPH3DDecompPlaneOrder *o2 = (const _zPH3DDecompPlaneOrder *)p2;

  if( o1->d != o2->d ) return o1->d < o2->d ? -1 : 1;
  return o1->id - o2->id;
}

/* unify identical planes, which are referred from edges by the smallest identifier of them. */
static bool _zPH3DDecompUnifyPlane(_zPH3DDecompWS *ws, double size)
{
  _zPH3DDecompPlaneOrder *order;
  const _zPH3DDecompPlane *p1, *p2;
  zVec3D dn;
  int i, j, n, *map;

  if( ( n = zArraySize(&ws->plane) ) == 0 ) return true;
  order = zAlloc( _zPH3DDecompPlaneOrder, n );
  map = zAlloc( int, n );
  if( !order || !map ){
    ZALLOCERROR();
    zFree( order );
    zFree( map );
    return false;
  }
  for( i=0; i<n; i++ ){
    order[i].d = zArrayElemNC(&ws->plane,i)->d;
    order[i].id = i;
    map[i] = -1;
  }
  qsort( order, n, sizeof(_zPH3DDecompPlaneOrder), _zPH3DDecompPlaneOrderCmp );
  for( i=0; i<n; i++ ){
    if( map[order[i].id] >= 0 ) continue;
    map[order[i].id] = order[i].id;
    p1 = zArrayElemNC(&ws->plane,order[i].id);
    for( j=i+1; j<n && order[j].d - order[i].d <= ws->cc.tol; j++ ){
      if( map[order[j].id] >= 0 ) continue;
      p2 = zArrayElemNC(&ws->plane,order[j].id);
      zVec3DSub( &p1->norm, &p2->norm, &dn );
      if( zVec3DNorm( &dn ) * size <= ws->cc.tol ) map[order[j].id] = order[i].id;
    }
  }
  for( i=0; i<zArraySize(&ws->edge); i++ )
    for( j=0; j<3; j++ )
      zArrayElemNC(&ws->edge,i)->plane[j] = map[zArrayElemNC(&ws->edge,i)->plane[j]];
  zFree( order );
  zFree( map );
  return true;
}

/* ********************************************************** */
/* convex decomposition: the current part
 * ********************************************************** */

/* identifier of a vertex in the current part, which is added to it if necessary (-1 if failed). */
static int _zPH3DDecompMeshVert(_zPH3DDecompWS *ws, int v)
{
  int id;

  if( ( id = zIndexElemNC(&ws->vmap,v) ) >= 0 ) return id;
  id = zArraySize(&ws->mesh.vert);
  if( !_zPH3DDecompPushVec( &ws->mesh.vert, zCC3DVert(&ws->cc,v) ) ||
      !_zCC3DIndexPush( &ws->mesh.org, v ) || !_zCC3DIndexPush( &ws->mesh.bound, 0 ) ) return -1;
  zIndexSetElemNC( &ws->vmap, v, id );
  return id;
}

/* check if the face to which a half-edge belongs is on the boundary of the current part. */
static bool _zPH3DDecompHEIsOnBoundary(_zPH3DDecompWS *ws, const zCC3DHalfEdge *h)
{
  int c;

  c = zCC3DFace(&ws->cc,h->face)->cell[1-h->side];
  return c < 0 || zIndexElemNC(&ws->cmap,c) < 0;
}

/* add a face of the i-th cell to the current part. A face on the boundary is added to the volume, and
 * the other is registered as a wall from the cell with the smaller identifier. */
static bool _zPH3DDecompMeshFace(_zPH3DDecompWS *ws, int i, int h0)
{
  _zPH3DDecompMesh *mesh;
  zCC3DHalfEdge *h;
  zVec3D *ref, *p0, *p1, *p2, d0, d1, d2, n;
  int g, j, k, a, num = 0;

  mesh = &ws->mesh;
  h = _zCC3DHE(&ws->cc,h0);
  if( _zPH3DDecompHEIsOnBoundary( ws, h ) ){
    ref = zArrayElemNC(&mesh->vert,0);
    p0 = zCC3DVert(&ws->cc,h->org);
    zVec3DSub( p0, ref, &d0 );
    for( g=h->next; _zCC3DHE(&ws->cc,g)->next!=h0; g=_zCC3DHE(&ws->cc,g)->next ){
      p1 = zCC3DVert(&ws->cc,_zCC3DHE(&ws->cc,g)->org);
      p2 = zCC3DVert(&ws->cc,_zCC3DHE(&ws->cc,_zCC3DHE(&ws->cc,g)->next)->org);
      zVec3DSub( p1, ref, &d1 );
      zVec3DSub( p2, ref, &d2 );
      zVec3DOuterProd( &d1, &d2, &n );
      mesh->vol += zVec3DInnerProd( &d0, &n ) / 6;
      if( ws->conc == 0 ) continue; /* triangles are not used */
      if( !_zCC3DIndexPush( &mesh->tri, zIndexElemNC(&ws->vmap,h->org) ) ||
          !_zCC3DIndexPush( &mesh->tri, zIndexElemNC(&ws->vmap,_zCC3DHE(&ws->cc,g)->org) ) ||
          !_zCC3DIndexPush( &mesh->tri, zIndexElemNC(&ws->vmap,_zCC3DHE(&ws->cc,_zCC3DHE(&ws->cc,g)->next)->org) ) ) return false;
    }
    g = h0;
    do{
      zIndexSetElemNC( &mesh->bound, zIndexElemNC(&ws->vmap,_zCC3DHE(&ws->cc,g)->org), 1 );
    } while( ( g = _zCC3DHE(&ws->cc,g)->next ) != h0 );
    return true;
  }
  j = zIndexElemNC( &ws->cmap, zCC3DFace(&ws->cc,h->face)->cell[1-h->side] );
  if( i > j ) return true;
  if( !_zCC3DIndexPush( &mesh->wall, i ) || !_zCC3DIndexPush( &mesh->wall, j ) ) return false;
  k = zArraySize(&mesh->wall);
  if( !_zCC3DIndexPush( &mesh->wall, 0 ) ) return false;
  g = h0;
  do{
    a = zIndexElemNC( &ws->vmap, _zCC3DHE(&ws->cc,g)->org );
    if( !_zCC3DIndexPush( &mesh->wall, a ) ) return false;
    num++;
  } while( ( g = _zCC3DHE(&ws->cc,g)->next ) != h0 );
  zIndexSetElemNC( &mesh->wall, k, num );
  return true;
}

/* add the i-th cell to the current part. */
static bool _zPH3DDecompMeshCell(_zPH3DDecompWS *ws, int i, int c)
{
  _zPH3DDecompMesh *mesh;
  zCC3DHalfEdge *h;
  int stamp, k, g, a, b, s[2];

  mesh = &ws->mesh;
  zArraySetSize( &ws->queue, 0 );
  stamp = ++ws->cc._stamp;
  g = zCC3DCell(&ws->cc,c)->he;
  _zCC3DHE(&ws->cc,g)->_aux = stamp;
  if( !_zCC3DIndexPush( &ws->queue, g ) ) return false;
  for( k=0; k<zArraySize(&ws->queue); k++ ){
    h = _zCC3DHE(&ws->cc,zIndexElemNC(&ws->queue,k));
    s[0] = h->next;
    s[1] = h->twin;
    for( a=0; a<2; a++ )
      if( _zCC3DHE(&ws->cc,s[a])->_aux != stamp ){
        _zCC3DHE(&ws->cc,s[a])->_aux = stamp;
        if( !_zCC3DIndexPush( &ws->queue, s[a] ) ) return false;
      }
  }
  /* vertices, where mark has the last cell to which the vertex was added */
  for( k=0; k<zArraySize(&ws->queue); k++ ){
    if( ( a = _zPH3DDecompMeshVert( ws, _zCC3DHE(&ws->cc,zIndexElemNC(&ws->queue,k))->org ) ) < 0 ) return false;
    if( !_zPH3DDecompExtend( &ws->mark, a+1 ) ) return false;
    if( zIndexElemNC(&ws->mark,a) == i ) continue;
    zIndexSetElemNC( &ws->mark, a, i );
    if( !_zCC3DIndexPush( &mesh->cv, a ) ) return false;
  }
  for( k=0; k<zArraySize(&ws->queue); k++ ){
    g = zIndexElemNC(&ws->queue,k);
    h = _zCC3DHE(&ws->cc,g);
    /* a face, which is represented by a half-edge registered to the face */
    if( zCC3DFace(&ws->cc,h->face)->he[h->side] == g && !_zPH3DDecompMeshFace( ws, i, g ) ) return false;
    /* an edge */
    a = zIndexElemNC( &ws->vmap, h->org );
    b = zIndexElemNC( &ws->vmap, _zCC3DHE(&ws->cc,h->next)->org );
    if( a < b && ( _zPH3DDecompHEIsOnBoundary( ws, h ) || _zPH3DDecompHEIsOnBoundary( ws, _zCC3DHE(&ws->cc,h->twin) ) ) )
      if( !_zCC3DIndexPush( &mesh->ce, a ) || !_zCC3DIndexPush( &mesh->ce, b ) ) return false;
  }
  return true;
}

/* make the current part from a set of cells. */
static bool _zPH3DDecompMeshCreate(_zPH3DDecompWS *ws, const zIndexStruct *cell)
{
  _zPH3DDecompMesh *mesh;
  int i;
  bool ret = false;

  mesh = &ws->mesh;
  mesh->cellnum = zArraySize(cell);
  zArraySetSize( &mesh->vert, 0 );
  zArraySetSize( &mesh->org, 0 );
  zArraySetSize( &mesh->cvhead, 0 );
  zArraySetSize( &mesh->cv, 0 );
  zArraySetSize( &mesh->cehead, 0 );
  zArraySetSize( &mesh->ce, 0 );
  zArraySetSize( &mesh->wall, 0 );
  zArraySetSize( &mesh->bound, 0 );
  zArraySetSize( &mesh->tri, 0 );
  zArraySetSize( &ws->mark, 0 );
  mesh->vol = 0;
  if( !_zPH3DDecompExtend( &ws->vmap, zCC3DVertNum(&ws->cc) ) ||
      !_zPH3DDecompExtend( &ws->cmap, zCC3DCellNum(&ws->cc) ) ) return false;
  for( i=0; i<mesh->cellnum; i++ )
    zIndexSetElemNC( &ws->cmap, zIndexElemNC(cell,i), i );
  for( i=0; i<mesh->cellnum; i++ )
    if( !_zCC3DIndexPush( &mesh->cvhead, zArraySize(&mesh->cv) ) ||
        !_zCC3DIndexPush( &mesh->cehead, zArraySize(&mesh->ce) ) ||
        !_zPH3DDecompMeshCell( ws, i, zIndexElemNC(cell,i) ) ) goto TERMINATE;
  if( !_zCC3DIndexPush( &mesh->cvhead, zArraySize(&mesh->cv) ) ||
      !_zCC3DIndexPush( &mesh->cehead, zArraySize(&mesh->ce) ) ) goto TERMINATE;
  if( zArraySize(&mesh->vert) > ws->distnum ){
    zFree( ws->dist );
    ws->distnum = 2 * zArraySize(&mesh->vert);
    if( !( ws->dist = zAlloc( double, ws->distnum ) ) ){
      ZALLOCERROR();
      ws->distnum = 0;
      goto TERMINATE;
    }
  }
  ret = true;
 TERMINATE:
  for( i=0; i<mesh->cellnum; i++ )
    zIndexSetElemNC( &ws->cmap, zIndexElemNC(cell,i), -1 );
  for( i=0; i<zArraySize(&mesh->org); i++ )
    zIndexSetElemNC( &ws->vmap, zIndexElemNC(&mesh->org,i), -1 );
  return ret;
}

/* ********************************************************** */
/* convex decomposition: connected components
 * ********************************************************** */

/* find the root of a disjoint set. */
static int _zPH3DDecompRoot(zIndexStruct *uf, int i)
{
  while( zIndexElemNC(uf,i) != i ){
    zIndexSetElemNC( uf, i, zIndexElemNC(uf,zIndexElemNC(uf,i)) );
    i = zIndexElemNC(uf,i);
  }
  return i;
}

/* unify two disjoint sets, where the smaller root remains. */
static void _zPH3DDecompUnite(zIndexStruct *uf, int i, int j)
{
  i = _zPH3DDecompRoot( uf, i );
  j = _zPH3DDecompRoot( uf, j );
  if( i < j )
    zIndexSetElemNC( uf, j, i );
  else
    zIndexSetElemNC( uf, i, j );
}

/* make each set a linked list that starts from its root. The first half of next has the next ones, and
 * the second half has the tails of the lists. A node with the disabled mark -2 is skipped. */
static void _zPH3DDecompLink(zIndexStruct *uf, zIndexStruct *next)
{
  int i, r, n;

  n = zArraySize(uf);
  for( i=0; i<n; i++ ){
    if( zIndexElemNC(next,i) == -2 ) continue;
    if( ( r = _zPH3DDecompRoot( uf, i ) ) != i )
      zIndexSetElemNC( next, zIndexElemNC(next,n+r), i );
    zIndexSetElemNC( next, i, -1 );
    zIndexSetElemNC( next, n+r, i );
  }
}

/* separate the cells of the current part into connected components. */
static bool _zPH3DDecompComponent(_zPH3DDecompWS *ws)
{
  int i, k;

  if( !_zPH3DDecompFill( &ws->uf, ws->mesh.cellnum, 0 ) || !_zPH3DDecompFill( &ws->next, 2*ws->mesh.cellnum, -1 ) ) return false;
  for( i=0; i<ws->mesh.cellnum; i++ ) zIndexSetElemNC( &ws->uf, i, i );
  for( k=0; k<zArraySize(&ws->mesh.wall); k+=3+zIndexElemNC(&ws->mesh.wall,k+2) )
    _zPH3DDecompUnite( &ws->uf, zIndexElemNC(&ws->mesh.wall,k), zIndexElemNC(&ws->mesh.wall,k+1) );
  _zPH3DDecompLink( &ws->uf, &ws->next );
  return true;
}

/* ********************************************************** */
/* convex decomposition: evaluation of cuts
 * ********************************************************** */

/* check if all points in the workspace are on a line. */
static bool _zPH3DDecompPointIsCollinear(_zPH3DDecompWS *ws)
{
  zVec3D *p, *q = NULL, d, e;
  double l, lmax = ws->cc.tol;
  int i;

  if( zArraySize(&ws->point) < 3 ) return true;
  p = zArrayElemNC(&ws->point,0);
  for( i=1; i<zArraySize(&ws->point); i++ )
    if( ( l = zVec3DDist( p, zArrayElemNC(&ws->point,i) ) ) > lmax ){
      lmax = l;
      q = zArrayElemNC(&ws->point,i);
    }
  if( !q ) return true;
  zVec3DSub( q, p, &d );
  for( i=1; i<zArraySize(&ws->point); i++ ){
    zVec3DSub( zArrayElemNC(&ws->point,i), p, &e );
    if( zVec3DOuterProdNorm( &d, &e ) > ws->cc.tol * lmax ) return false;
  }
  return true;
}

/* volume and tolerance of the convex hull of the points in the workspace, which are zero if the points
 * are degenerate. */
static double _zPH3DDecompHull(_zPH3DDecompWS *ws, zPH3D *hull, double *lim)
{
  zVec3DData data;
  double area = 0;
  int i;

  zPH3DInit( hull );
  *lim = 0;
  if( _zPH3DDecompPointIsCollinear( ws ) ) return 0;
  zVec3DDataAssignArrayDirect( &data, zArrayBuf(&ws->point), zArraySize(&ws->point) );
  if( !zVec3DDataConvexHull( &data, hull ) ) zPH3DInit( hull );
  zVec3DDataDestroy( &data );
  for( i=0; i<zPH3DFaceNum(hull); i++ )
    area += zTri3DArea( zPH3DFace(hull,i) );
  *lim = _ZEO_PH3D_DECOMP_RTOL * ws->cc.tol * area;
  return zPH3DVolume( hull );
}

/* surface area of a convex hull restored from the tolerance of the volume of it. */
#define _zPH3DDecompHullArea(ws,lim) ( (lim) / ( _ZEO_PH3D_DECOMP_RTOL * (ws)->cc.tol ) )

/* signed distances of vertices of the current part from a plane. It returns the false value if the plane
 * does not cross the part. */
static bool _zPH3DDecompDist(_zPH3DDecompWS *ws, const zVec3D *p, const zVec3D *norm)
{
  zVec3D d;
  double tol;
  int i;
  bool behind = false, front = false;

  tol = 2 * ws->cc.tol; /* safely larger than that of cuts of cells */
  for( i=0; i<zArraySize(&ws->mesh.vert); i++ ){
    zVec3DSub( zArrayElemNC(&ws->mesh.vert,i), p, &d );
    ws->dist[i] = zVec3DInnerProd( norm, &d );
    if( ws->dist[i] > tol ) front = true; else
    if( ws->dist[i] <-tol ) behind = true; else
      ws->dist[i] = 0;
  }
  return behind && front;
}

/* separate the cells of the current part cut by a plane into connected components, where the parts of
 * the i-th cell behind and in front of the plane are the 2i-th and the 2i+1-th nodes. */
static bool _zPH3DDecompCutComponent(_zPH3DDecompWS *ws)
{
  _zPH3DDecompMesh *mesh;
  int i, k, n;
  bool side[2];

  mesh = &ws->mesh;
  n = 2 * mesh->cellnum;
  if( !_zPH3DDecompFill( &ws->uf, n, 0 ) || !_zPH3DDecompFill( &ws->next, 2*n, -1 ) ) return false;
  for( i=0; i<n; i++ ) zIndexSetElemNC( &ws->uf, i, i );
  for( i=0; i<mesh->cellnum; i++ ){
    side[0] = side[1] = false;
    for( k=zIndexElemNC(&mesh->cvhead,i); k<zIndexElemNC(&mesh->cvhead,i+1); k++ ){
      if( ws->dist[zIndexElemNC(&mesh->cv,k)] < 0 ) side[0] = true;
      if( ws->dist[zIndexElemNC(&mesh->cv,k)] > 0 ) side[1] = true;
    }
    if( !side[0] ) zIndexSetElemNC( &ws->next, 2*i, -2 );
    if( !side[1] ) zIndexSetElemNC( &ws->next, 2*i+1, -2 );
  }
  for( k=0; k<zArraySize(&mesh->wall); k+=3+n ){
    n = zIndexElemNC(&mesh->wall,k+2);
    side[0] = side[1] = false;
    for( i=0; i<n; i++ ){
      if( ws->dist[zIndexElemNC(&mesh->wall,k+3+i)] < 0 ) side[0] = true;
      if( ws->dist[zIndexElemNC(&mesh->wall,k+3+i)] > 0 ) side[1] = true;
    }
    for( i=0; i<2; i++ )
      if( side[i] )
        _zPH3DDecompUnite( &ws->uf, 2*zIndexElemNC(&mesh->wall,k)+i, 2*zIndexElemNC(&mesh->wall,k+1)+i );
  }
  _zPH3DDecompLink( &ws->uf, &ws->next );
  return true;
}

/* add vertices of a node (see _zPH3DDecompCutComponent()) on the boundary of the current part to the
 * points of which the convex hull is computed. mark has the last component to which a vertex was added. */
static bool _zPH3DDecompCutPoint(_zPH3DDecompWS *ws, int node, int root)
{
  _zPH3DDecompMesh *mesh;
  zVec3D *p0, *p1, p;
  double d0, d1;
  int i, k, a, b, sign;

  mesh = &ws->mesh;
  i = node / 2;
  sign = node % 2 ? 1 : -1;
  for( k=zIndexElemNC(&mesh->cvhead,i); k<zIndexElemNC(&mesh->cvhead,i+1); k++ ){
    a = zIndexElemNC(&mesh->cv,k);
    if( zIndexElemNC(&mesh->bound,a) == 0 || zIndexElemNC(&ws->mark,a) == root || sign * ws->dist[a] < 0 ) continue;
    zIndexSetElemNC( &ws->mark, a, root );
    if( !_zPH3DDecompPushVec( &ws->point, zArrayElemNC(&mesh->vert,a) ) ) return false;
  }
  for( k=zIndexElemNC(&mesh->cehead,i); k<zIndexElemNC(&mesh->cehead,i+1); k+=2 ){
    a = zIndexElemNC(&mesh->ce,k);
    b = zIndexElemNC(&mesh->ce,k+1);
    d0 = ws->dist[a];
    d1 = ws->dist[b];
    if( d0 * d1 >= 0 ) continue;
    p0 = zArrayElemNC(&mesh->vert,a);
    p1 = zArrayElemNC(&mesh->vert,b);
    zVec3DMul( p0, d1/(d1-d0), &p );
    zVec3DCatDRC( &p, -d0/(d1-d0), p1 );
    if( !_zPH3DDecompPushVec( &ws->point, &p ) ) return false;
  }
  return true;
}

/* sum of the volumes of the convex hulls of the connected components after a cut of the current part by a
 * plane. The computation is terminated if the sum exceeds a limit. It returns HUGE_VAL if the plane does
 * not cross the part, and a negative value if it fails. */
static double _zPH3DDecompEvalCut(_zPH3DDecompWS *ws, const _zPH3DDecompPlane *plane, double limit)
{
  zPH3D hull;
  double cost = 0, lim;
  int i, k;

  if( !_zPH3DDecompDist( ws, &plane->p, &plane->norm ) ) return HUGE_VAL;
  if( !_zPH3DDecompCutComponent( ws ) || !_zPH3DDecompFill( &ws->mark, zArraySize(&ws->mesh.vert), -1 ) ) return -1;
  for( i=0; i<zArraySize(&ws->uf) && cost<limit; i++ ){
    if( zIndexElemNC(&ws->next,i) == -2 || zIndexElemNC(&ws->uf,i) != i ) continue;
    zArraySetSize( &ws->point, 0 );
    for( k=i; k>=0; k=zIndexElemNC(&ws->next,k) )
      if( !_zPH3DDecompCutPoint( ws, k, i ) ) return -1;
    cost += _zPH3DDecompHull( ws, &hull, &lim );
    zPH3DDestroy( &hull );
  }
  return cost;
}

/* penalty for a plane in approximate decomposition, which is the smaller if it crosses the wider bridges near
 * the middle of them, or if it resolves the more reflex edges. The latter is dominant for shapes with flat
 * faces, and the former is for those with curved surfaces. resolve is the ratio of the total length of
 * reflex edges resolved by the plane to that of all in the current part. */
static double _zPH3DDecompPenalty(_zPH3DDecompWS *ws, const _zPH3DDecompPlane *plane, double resolve, double hullvol)
{
  _zPH3DDecompBridge *br;
  zVec3D d;
  double d0, d1, sum = 0, cross = 0;
  int i;

  if( ws->conc == 0 ) return 0;
  for( i=0; i<zArraySize(&ws->bridge); i++ ){
    br = zArrayElemNC(&ws->bridge,i);
    zVec3DSub( &br->v[0], &plane->p, &d );
    d0 = zVec3DInnerProd( &plane->norm, &d );
    zVec3DSub( &br->v[1], &plane->p, &d );
    d1 = zVec3DInnerProd( &plane->norm, &d );
    sum += br->weight;
    if( d0 * d1 < 0 ) cross += br->weight * 2 * zMin( fabs(d0), fabs(d1) ) / ( fabs(d0) + fabs(d1) );
  }
  resolve = zMin( _ZEO_PH3D_DECOMP_RESOLVE_GAIN * resolve, 1 );
  if( sum > 0 ) resolve = zMax( resolve, cross / sum );
  return _ZEO_PH3D_DECOMP_PENALTY_WEIGHT * hullvol * ( 1 - resolve );
}

/* ratio of the number of reflex edges of a part left after a cut by a plane to that before the cut, where
 * an edge across the plane is counted twice, since it is left on both sides. */
static double _zPH3DDecompRemain(_zPH3DDecompWS *ws, const _zPH3DDecompPart *part, int id)
{
  const _zPH3DDecompPlane *plane;
  const _zPH3DDecompEdge *edge;
  zVec3D d;
  double s[2];
  int i, k, num = 0;

  if( zArraySize(&part->edge) == 0 ) return 0;
  plane = zArrayElemNC( &ws->plane, id );
  for( i=0; i<zArraySize(&part->edge); i++ ){
    edge = zArrayElemNC( &ws->edge, zIndexElemNC(&part->edge,i) );
    if( edge->plane[0] == id || edge->plane[1] == id || edge->plane[2] == id ) continue; /* resolved */
    for( k=0; k<2; k++ ){
      zVec3DSub( &edge->v[k], &plane->p, &d );
      s[k] = zVec3DInnerProd( &plane->norm, &d );
    }
    num += zMin( s[0], s[1] ) < -ws->cc.tol && zMax( s[0], s[1] ) > ws->cc.tol ? 2 : 1;
  }
  return (double)num / zArraySize(&part->edge);
}

/* evaluate a plane, and add it to the candidates if it crosses the current part. */
static bool _zPH3DDecompCandAdd(_zPH3DDecompWS *ws, const _zPH3DDecompPart *part, int id, double resolve, double hullvol, double *best)
{
  _zPH3DDecompPlane *plane;
  double penalty;

  plane = zArrayElemNC( &ws->plane, id );
  penalty = _zPH3DDecompPenalty( ws, plane, resolve, hullvol )
          + _ZEO_PH3D_DECOMP_REMAIN_WEIGHT * hullvol * _zPH3DDecompRemain( ws, part, id );
  if( ( plane->cost = _zPH3DDecompEvalCut( ws, plane, *best - penalty ) ) < 0 ) return false;
  if( plane->cost == HUGE_VAL ) return true;
  plane->cost += penalty;
  *best = zMin( *best, plane->cost );
  return _zCC3DIndexPush( &ws->cand, id );
}

/* axis-aligned bounding box of the current part. */
static void _zPH3DDecompMeshAABB(_zPH3DDecompWS *ws, zAABox3D *box)
{
  int i;

  zVec3DCopy( zArrayElemNC(&ws->mesh.vert,0), &box->min );
  zVec3DCopy( zArrayElemNC(&ws->mesh.vert,0), &box->max );
  for( i=1; i<zArraySize(&ws->mesh.vert); i++ )
    zAABox3DEnlarge( box, zArrayElemNC(&ws->mesh.vert,i) );
}

/* add planes perpendicular to the axes at regular intervals to the candidates. */
static bool _zPH3DDecompCandAxis(_zPH3DDecompWS *ws, const _zPH3DDecompPart *part, const zAABox3D *box, double hullvol, double *best)
{
  zVec3D p, norm;
  int i, k;

  for( k=0; k<3; k++ ){
    zVec3DZero( &norm );
    norm.e[k] = 1;
    for( i=1; i<=_ZEO_PH3D_DECOMP_AXIS_NUM; i++ ){
      zVec3DCopy( &box->min, &p );
      p.e[k] += ( box->max.e[k] - box->min.e[k] ) * i / ( _ZEO_PH3D_DECOMP_AXIS_NUM + 1 );
      if( !_zPH3DDecompAddPlane( ws, &p, &norm ) ||
          !_zPH3DDecompCandAdd( ws, part, zArraySize(&ws->plane)-1, 0, hullvol, best ) ) return false;
    }
  }
  return true;
}

/* choose up to a certain number of planes that resolve reflex edges in the current part in the order of
 * the total length of them. Edges out of the part are removed from it. */
static bool _zPH3DDecompCandEdge(_zPH3DDecompWS *ws, _zPH3DDecompPart *part, const zAABox3D *box, double hullvol, double *best)
{
  _zPH3DDecompPlaneOrder *order;
  _zPH3DDecompEdge *edge;
  _zPH3DDecompPlane *plane;
  double total = 0;
  int i, j, k, n, num;
  bool ret = false;

  num = ws->conc > 0 ? _ZEO_PH3D_DECOMP_PLANE_NUM_APPROX : _ZEO_PH3D_DECOMP_PLANE_NUM;
  zArraySetSize( &ws->cand, 0 );
  for( n=0, i=0; i<zArraySize(&part->edge); i++ ){
    edge = zArrayElemNC( &ws->edge, zIndexElemNC(&part->edge,i) );
    for( k=0; k<3; k++ )
      if( zMax( edge->v[0].e[k], edge->v[1].e[k] ) < box->min.e[k] - ws->cc.tol ||
          zMin( edge->v[0].e[k], edge->v[1].e[k] ) > box->max.e[k] + ws->cc.tol ) break;
    if( k < 3 ) continue;
    zIndexSetElemNC( &part->edge, n, zIndexElemNC(&part->edge,i) );
    n++;
    for( j=0; j<3; j++ ){
      plane = zArrayElemNC( &ws->plane, edge->plane[j] );
      if( plane->weight == 0 && !_zCC3DIndexPush( &ws->cand, edge->plane[j] ) ) return false;
      plane->weight += ( j < 2 ? 1 : _ZEO_PH3D_DECOMP_BISECT_WEIGHT ) * zVec3DDist( &edge->v[0], &edge->v[1] );
    }
    total += zVec3DDist( &edge->v[0], &edge->v[1] );
  }
  zArraySetSize( &part->edge, n );
  if( ( n = zArraySize(&ws->cand) ) == 0 ) return true;
  if( !( order = zAlloc( _zPH3DDecompPlaneOrder, n ) ) ){
    ZALLOCERROR();
    return false;
  }
  for( i=0; i<n; i++ ){
    order[i].id = zIndexElemNC(&ws->cand,i);
    plane = zArrayElemNC( &ws->plane, order[i].id );
    order[i].d = -plane->weight;
    plane->weight = 0;
  }
  qsort( order, n, sizeof(_zPH3DDecompPlaneOrder), _zPH3DDecompPlaneOrderCmp );
  zArraySetSize( &ws->cand, 0 );
  for( i=0; i<n && zArraySize(&ws->cand)<num; i++ )
    if( !_zPH3DDecompCandAdd( ws, part, order[i].id, -order[i].d/total, hullvol, best ) ) goto TERMINATE;
  ret = true;
 TERMINATE:
  zFree( order );
  return ret;
}

/* choose candidates of the cutting plane of a part. */
static bool _zPH3DDecompCand(_zPH3DDecompWS *ws, _zPH3DDecompPart *part)
{
  zAABox3D box;
  double hullvol, best = HUGE_VAL;

  _zPH3DDecompMeshAABB( ws, &box );
  hullvol = zPH3DVolume( &part->hull );
  return _zPH3DDecompCandEdge( ws, part, &box, hullvol, &best ) &&
         ( ws->conc == 0 || _zPH3DDecompCandAxis( ws, part, &box, hullvol, &best ) );
}

/* ********************************************************** */
/* convex decomposition: concavity
 * ********************************************************** */

/* maximum depth of vertices on the boundary of the current part in the convex hull of it. It returns a
 * negative value if it fails. */
static double _zPH3DDecompDepth(_zPH3DDecompWS *ws, const zPH3D *hull)
{
  zTri3D *tri;
  zVec3D d;
  double depth, s, max = 0;
  int i, j, k, last = 0;

  /* thin faces are omitted, since the normal vectors of them are inaccurate */
  zArraySetSize( &ws->flag, 0 );
  for( i=0; i<zPH3DFaceNum(hull); i++ ){
    tri = zPH3DFace(hull,i);
    for( s=0, j=0; j<3; j++ ) s = zMax( s, zVec3DDist( zTri3DVert(tri,j), zTri3DVertNext(tri,j) ) );
    if( 2 * zTri3DArea( tri ) > _ZEO_PH3D_DECOMP_RTOL * ws->cc.tol * s && !_zCC3DIndexPush( &ws->flag, i ) ) return -1;
  }
  if( zArraySize(&ws->flag) == 0 ) return 0;
  for( i=0; i<zArraySize(&ws->mesh.vert); i++ ){
    if( zIndexElemNC(&ws->mesh.bound,i) == 0 ) continue;
    /* the search begins with the closest face to the previous vertex */
    for( depth=HUGE_VAL, k=last, j=0; j<zArraySize(&ws->flag) && depth>max; j++, k=(k+1)%zArraySize(&ws->flag) ){
      tri = zPH3DFace(hull,zIndexElemNC(&ws->flag,k));
      zVec3DSub( zTri3DVert(tri,0), zArrayElemNC(&ws->mesh.vert,i), &d );
      if( ( s = zVec3DInnerProd( zTri3DNorm(tri), &d ) ) < depth ){
        depth = s;
        last = k;
      }
    }
    max = zMax( max, depth );
  }
  return max;
}

/* make triangles on the boundary of the current part. */
static bool _zPH3DDecompTriCreate(_zPH3DDecompWS *ws)
{
  _zPH3DDecompTri *tri;
  int i, j;

  zArraySetSize( &ws->tri, 0 );
  ws->trilast = 0;
  zArrayExpand( &ws->tri, _zPH3DDecompTri, zArraySize(&ws->mesh.tri)/3 );
  if( zArraySize(&ws->tri) != zArraySize(&ws->mesh.tri)/3 ) return false;
  for( i=0; i<zArraySize(&ws->tri); i++ ){
    tri = zArrayElemNC(&ws->tri,i);
    for( j=0; j<3; j++ ) zVec3DCopy( zArrayElemNC(&ws->mesh.vert,zIndexElemNC(&ws->mesh.tri,3*i+j)), &tri->v[j] );
    zVec3DAdd( &tri->v[0], &tri->v[1], &tri->center );
    zVec3DAddDRC( &tri->center, &tri->v[2] );
    zVec3DDivDRC( &tri->center, 3 );
    for( tri->radius=0, j=0; j<3; j++ ) tri->radius = zMax( tri->radius, zVec3DDist( &tri->center, &tri->v[j] ) );
  }
  return true;
}

/* distance from a point to a triangle, which is not computed from the normal vector of the triangle, since
 * it might be thin or degenerate. */
static double _zPH3DDecompPointTriDist(const zVec3D *p, const zVec3D v[3])
{
  zVec3D e0, e1, d;
  double a, b, c, d0, d1, det, s, t, l, min = HUGE_VAL;
  int i;

  zVec3DSub( &v[1], &v[0], &e0 );
  zVec3DSub( &v[2], &v[0], &e1 );
  zVec3DSub( p, &v[0], &d );
  a = zVec3DSqrNorm( &e0 );
  b = zVec3DInnerProd( &e0, &e1 );
  c = zVec3DSqrNorm( &e1 );
  if( ( det = a * c - b * b ) > zTOL * a * c ){
    d0 = zVec3DInnerProd( &e0, &d );
    d1 = zVec3DInnerProd( &e1, &d );
    s = ( c * d0 - b * d1 ) / det;
    t = ( a * d1 - b * d0 ) / det;
    if( s >= 0 && t >= 0 && s + t <= 1 ){
      zVec3DCatDRC( &d, -s, &e0 );
      zVec3DCatDRC( &d, -t, &e1 );
      return zVec3DNorm( &d );
    }
  }
  for( i=0; i<3; i++ ){
    zVec3DSub( &v[(i+1)%3], &v[i], &e0 );
    zVec3DSub( p, &v[i], &d );
    s = ( l = zVec3DSqrNorm( &e0 ) ) > 0 ? zVec3DInnerProd( &e0, &d ) / l : 0;
    s = zLimit( s, 0, 1 );
    zVec3DCatDRC( &d, -s, &e0 );
    min = zMin( min, zVec3DSqrNorm( &d ) );
  }
  return sqrt( min );
}

/* distance from a point to the boundary of the current part, an upper bound of which is d. The computation
 * is terminated if it is found not to be larger than gap. */
static double _zPH3DDecompTriDist(_zPH3DDecompWS *ws, const zVec3D *p, double d, double gap)
{
  _zPH3DDecompTri *tri;
  double s;
  int i, k;

  for( k=ws->trilast, i=0; i<zArraySize(&ws->tri) && d>gap; i++, k=(k+1)%zArraySize(&ws->tri) ){
    tri = zArrayElemNC(&ws->tri,k);
    if( zVec3DSqrDist( p, &tri->center ) >= zSqr( d + tri->radius ) ) continue;
    if( ( s = _zPH3DDecompPointTriDist( p, tri->v ) ) < d ){
      d = s;
      ws->trilast = k;
    }
  }
  return d;
}

/* maximum distance from points sampled on a face of the convex hull at intervals of up to h to the
 * boundary of the current part. The initial value is given by gap. */
static double _zPH3DDecompFaceGap(_zPH3DDecompWS *ws, const zTri3D *face, double h, double gap)
{
  zVec3D *a, *b, *c, p0, p1, p;
  double l, len = 0, s;
  int i, j, k = 0, m, n;

  for( i=0; i<3; i++ )
    if( ( l = zVec3DDist( zTri3DVert(face,i), zTri3DVertNext(face,i) ) ) > len ){
      len = l;
      k = i;
    }
  if( len <= gap ) return gap; /* vertices of the face are on the boundary */
  a = zTri3DVert(face,k);
  b = zTri3DVert(face,(k+1)%3);
  c = zTri3DVert(face,(k+2)%3);
  m = zMax( (int)ceil( 2 * zTri3DArea( face ) / ( len * h ) ), 1 );
  for( i=0; i<m; i++ ){
    s = ( i + 0.5 ) / m;
    zVec3DInterDiv( a, c, s, &p0 );
    zVec3DInterDiv( b, c, s, &p1 );
    n = zMax( (int)ceil( ( 1 - s ) * len / h ), 1 );
    for( j=0; j<n; j++ ){
      zVec3DInterDiv( &p0, &p1, ( j + 0.5 ) / n, &p );
      l = zMin3( zVec3DDist( &p, a ), zVec3DDist( &p, b ), zVec3DDist( &p, c ) );
      if( l > gap ) l = _zPH3DDecompTriDist( ws, &p, l, gap );
      gap = zMax( gap, l );
    }
  }
  return gap;
}

/* register edges of a face of the convex hull as bridges. */
static bool _zPH3DDecompAddBridge(_zPH3DDecompWS *ws, const zTri3D *face, double gap)
{
  _zPH3DDecompBridge *br;
  int i;

  for( i=0; i<3; i++ ){
    _zCC3DArrayPush( &ws->bridge, _zPH3DDecompBridge, br );
    if( !br ) return false;
    zVec3DCopy( zTri3DVert(face,i), &br->v[0] );
    zVec3DCopy( zTri3DVertNext(face,i), &br->v[1] );
    br->weight = gap * zVec3DDist( &br->v[0], &br->v[1] );
  }
  return true;
}

/* concavity of the current part, the area of the convex hull of which is given. If bridge is the true
 * value, bridges are also found. Otherwise, the computation is terminated if it exceeds the tolerance.
 * It returns a negative value if it fails. */
static double _zPH3DDecompConcavity(_zPH3DDecompWS *ws, const zPH3D *hull, double area, bool bridge)
{
  double conc, gap, h;
  int i;

  if( ( conc = _zPH3DDecompDepth( ws, hull ) ) < 0 ) return -1;
  if( !bridge && conc > ws->conc ) return conc;
  if( !_zPH3DDecompTriCreate( ws ) ) return -1;
  h = zMax( ws->conc, sqrt( area / _ZEO_PH3D_DECOMP_SAMPLE_NUM ) );
  for( i=0; i<zPH3DFaceNum(hull); i++ ){
    if( bridge ){
      gap = _zPH3DDecompFaceGap( ws, zPH3DFace(hull,i), h, _ZEO_PH3D_DECOMP_BRIDGE_GAP * ws->conc );
      if( gap > _ZEO_PH3D_DECOMP_BRIDGE_GAP * ws->conc && !_zPH3DDecompAddBridge( ws, zPH3DFace(hull,i), gap ) ) return -1;
      conc = zMax( conc, gap );
    } else
    if( ( conc = _zPH3DDecompFaceGap( ws, zPH3DFace(hull,i), h, conc ) ) > ws->conc ) break;
  }
  return conc;
}

/* ********************************************************** */
/* convex decomposition: division of parts
 * ********************************************************** */

/* side of a plane on which the farthest vertex of a cell from it lies: 0 if behind the plane, or 1 if in
 * front of it. */
static int _zPH3DDecompCellSide(_zPH3DDecompWS *ws, int c, const zPlane3D *plane)
{
  zCC3DFace *f;
  double d, dmin = 0, dmax = 0;
  int i, s, h;

  for( i=0; i<zCC3DFaceNum(&ws->cc); i++ ){
    f = zCC3DFace(&ws->cc,i);
    for( s=0; s<2; s++ ){
      if( f->cell[s] != c ) continue;
      h = f->he[s];
      do{
        d = zPlane3DDistFromPoint( plane, zCC3DVert(&ws->cc,_zCC3DHE(&ws->cc,h)->org) );
        dmin = zMin( dmin, d );
        dmax = zMax( dmax, d );
      } while( ( h = _zCC3DHE(&ws->cc,h)->next ) != f->he[s] );
    }
  }
  return dmax > -dmin ? 1 : 0;
}

/* cut a part by a plane. The parts behind and in front of the plane are pushed to the stack.
 * returns 1 if the part is divided, 0 if not, and -1 if failed. */
static int _zPH3DDecompCut(_zPH3DDecompWS *ws, const _zPH3DDecompPart *part, int id)
{
  _zPH3DDecompPart *child[2];
  _zPH3DDecompPlane *pl;
  _zPH3DDecompEdge *edge;
  zPlane3D plane;
  zVec3D org;
  double d[2];
  int i, k, c, cf, ret;

  k = zArraySize(&ws->stack);
  if( !_zPH3DDecompPartPush( &ws->stack ) || !_zPH3DDecompPartPush( &ws->stack ) ) return -1;
  child[0] = zArrayElemNC(&ws->stack,k);
  child[1] = zArrayElemNC(&ws->stack,k+1);
  pl = zArrayElemNC(&ws->plane,id);
  zVec3DCopy( &pl->p, &org );
  zPlane3DCreate( &plane, &org, &pl->norm );
  ws->cc._tag++;
  ws->cc._plane++;
  for( i=0; i<zArraySize(&part->cell); i++ ){
    c = zIndexElemNC(&part->cell,i);
    if( ( ret = _zCC3DSplit( &ws->cc, c, &plane, ws->cc._tag, &cf ) ) < 0 )
      ret = _zPH3DDecompCellSide( ws, c, &plane ); /* a numerically inconsistent cell is not cut */
    if( !_zCC3DIndexPush( &child[ret==1?1:0]->cell, c ) ) return -1;
    if( ret == 2 && !_zCC3DIndexPush( &child[1]->cell, cf ) ) return -1;
  }
  if( zArraySize(&child[0]->cell) == 0 || zArraySize(&child[1]->cell) == 0 ){
    _zPH3DDecompPartFree( child[0] );
    _zPH3DDecompPartFree( child[1] );
    zArraySetSize( &ws->stack, k );
    return 0;
  }
  for( i=0; i<zArraySize(&part->edge); i++ ){
    edge = zArrayElemNC(&ws->edge,zIndexElemNC(&part->edge,i));
    if( edge->plane[0] == id || edge->plane[1] == id || edge->plane[2] == id ) continue; /* resolved */
    for( c=0; c<2; c++ ) d[c] = zPlane3DDistFromPoint( &plane, &edge->v[c] );
    if( zMin( d[0], d[1] ) <= ws->cc.tol && !_zCC3DIndexPush( &child[0]->edge, zIndexElemNC(&part->edge,i) ) ) return -1;
    if( zMax( d[0], d[1] ) >=-ws->cc.tol && !_zCC3DIndexPush( &child[1]->edge, zIndexElemNC(&part->edge,i) ) ) return -1;
  }
  return 1;
}

/* cut a part by the best candidate of the planes. If some of them are even, the first one, namely, that
 * which resolves the longest reflex edges is chosen. */
static int _zPH3DDecompCutBest(_zPH3DDecompWS *ws, const _zPH3DDecompPart *part)
{
  _zPH3DDecompPlane *plane;
  double best;
  int i, id, ret;

  while( 1 ){
    best = HUGE_VAL;
    id = -1;
    for( i=0; i<zArraySize(&ws->cand); i++ ){
      plane = zArrayElemNC(&ws->plane,zIndexElemNC(&ws->cand,i));
      if( plane->cost < best * ( 1 - _ZEO_PH3D_DECOMP_COST_RTOL ) ){
        best = plane->cost;
        id = zIndexElemNC(&ws->cand,i);
      }
    }
    if( id < 0 ) return 0;
    if( ( ret = _zPH3DDecompCut( ws, part, id ) ) != 0 ) return ret;
    zArrayElemNC(&ws->plane,id)->cost = HUGE_VAL;
  }
}

/* push connected components of the current part to the stack, if it consists of more than one.
 * returns the number of the components, or -1 if failed. */
static int _zPH3DDecompSeparate(_zPH3DDecompWS *ws, const _zPH3DDecompPart *part)
{
  _zPH3DDecompPart *child;
  int i, k, num = 0;

  if( !_zPH3DDecompComponent( ws ) ) return -1;
  for( i=0; i<zArraySize(&ws->uf); i++ )
    if( zIndexElemNC(&ws->uf,i) == i ) num++;
  if( num <= 1 ) return num;
  for( i=0; i<zArraySize(&ws->uf); i++ ){
    if( zIndexElemNC(&ws->uf,i) != i ) continue;
    if( !( child = _zPH3DDecompPartPush( &ws->stack ) ) ) return -1;
    for( k=i; k>=0; k=zIndexElemNC(&ws->next,k) )
      if( !_zCC3DIndexPush( &child->cell, zIndexElemNC(&part->cell,k) ) ) return -1;
    for( k=0; k<zArraySize(&part->edge); k++ )
      if( !_zCC3DIndexPush( &child->edge, zIndexElemNC(&part->edge,k) ) ) return -1;
  }
  return num;
}

/* separate a part into cells, which are pushed to the stack. */
static bool _zPH3DDecompSeparateCell(_zPH3DDecompWS *ws, const _zPH3DDecompPart *part)
{
  _zPH3DDecompPart *child;
  int i;

  for( i=0; i<zArraySize(&part->cell); i++ )
    if( !( child = _zPH3DDecompPartPush( &ws->stack ) ) ||
        !_zCC3DIndexPush( &child->cell, zIndexElemNC(&part->cell,i) ) ) return false;
  return true;
}

/* convex hull of the current part. */
static bool _zPH3DDecompPartHull(_zPH3DDecompWS *ws, _zPH3DDecompPart *part)
{
  int i;

  zArraySetSize( &ws->point, 0 );
  for( i=0; i<zArraySize(&ws->mesh.vert); i++ )
    if( zIndexElemNC(&ws->mesh.bound,i) &&
        !_zPH3DDecompPushVec( &ws->point, zArrayElemNC(&ws->mesh.vert,i) ) ) return false;
  part->vol = ws->mesh.vol;
  _zPH3DDecompHull( ws, &part->hull, &part->lim );
  return true;
}

/* check if a part does not need to be divided, and find bridges otherwise.
 * returns 1 if it does not, 0 if it does, and -1 if failed. */
static int _zPH3DDecompIsDone(_zPH3DDecompWS *ws, const _zPH3DDecompPart *part)
{
  double excess, area, conc;

  zArraySetSize( &ws->bridge, 0 );
  excess = zPH3DVolume( &part->hull ) - part->vol;
  if( ws->mesh.cellnum == 1 || excess <= part->lim ) return 1;
  if( ws->conc == 0 ) return 0;
  area = _zPH3DDecompHullArea( ws, part->lim );
  if( ( conc = _zPH3DDecompConcavity( ws, &part->hull, area, true ) ) < 0 ) return -1;
  return conc <= ws->conc && excess <= ws->conc * area ? 1 : 0;
}

/* divide a part, or move it to the array of convex parts if it is convex. */
static bool _zPH3DDecompDivide(_zPH3DDecompWS *ws, _zPH3DDecompPart *part)
{
  _zPH3DDecompPart *cp;
  int ret, num;

  if( !_zPH3DDecompMeshCreate( ws, &part->cell ) ) return false;
  if( ( ret = _zPH3DDecompSeparate( ws, part ) ) < 0 ) return false;
  if( ret > 1 ) return true;
  if( !_zPH3DDecompPartHull( ws, part ) ) return false;
  if( ( ret = _zPH3DDecompIsDone( ws, part ) ) < 0 ) return false;
  if( ret == 0 ){
    num = zArraySize(&ws->plane);
    if( !_zPH3DDecompCand( ws, part ) || ( ret = _zPH3DDecompCutBest( ws, part ) ) < 0 ) return false;
    zArraySetSize( &ws->plane, num ); /* planes perpendicular to the axes are used only once */
    return ret > 0 || _zPH3DDecompSeparateCell( ws, part );
  }
  if( !( cp = _zPH3DDecompPartPush( &ws->part ) ) ) return false;
  zArrayMoveTo( &part->cell, &cp->cell );
  zArrayMoveTo( zPH3DVertArray(&part->hull), zPH3DVertArray(&cp->hull) );
  zArrayMoveTo( zPH3DFaceArray(&part->hull), zPH3DFaceArray(&cp->hull) );
  cp->vol = part->vol;
  cp->lim = part->lim;
  return true;
}

/* divide a polyhedron into convex parts. */
static bool _zPH3DDecompDivideAll(_zPH3DDecompWS *ws)
{
  _zPH3DDecompPart *cp, part;
  int i;
  bool ret = true;

  if( !( cp = _zPH3DDecompPartPush( &ws->stack ) ) ) return false;
  for( i=0; i<zCC3DCellNum(&ws->cc); i++ )
    if( zCC3DCellIsSolid(&ws->cc,i) && !_zCC3DIndexPush( &cp->cell, i ) ) return false;
  for( i=0; i<zArraySize(&ws->edge); i++ )
    if( !_zCC3DIndexPush( &cp->edge, i ) ) return false;
  while( ret && zArraySize(&ws->stack) > 0 ){
    /* the part is taken out of the stack, since the array of the stack can be reallocated */
    zCopy( _zPH3DDecompPart, zArrayHead(&ws->stack), &part );
    zArraySetSize( &ws->stack, zArraySize(&ws->stack)-1 );
    ret = _zPH3DDecompDivide( ws, &part );
    _zPH3DDecompPartFree( &part );
  }
  return ret;
}

/* ********************************************************** */
/* convex decomposition: merge of parts
 * ********************************************************** */

/* convex hull of the union of two parts. It returns the false value if failed. */
static bool _zPH3DDecompUnionHull(_zPH3DDecompWS *ws, int i, int j, zPH3D *hull, double *lim)
{
  const zPH3D *h[2];
  int k, l;

  h[0] = &zArrayElemNC(&ws->part,i)->hull;
  h[1] = &zArrayElemNC(&ws->part,j)->hull;
  zArraySetSize( &ws->point, 0 );
  for( k=0; k<2; k++ )
    for( l=0; l<zPH3DVertNum(h[k]); l++ )
      if( !_zPH3DDecompPushVec( &ws->point, zPH3DVert(h[k],l) ) ) return false;
  _zPH3DDecompHull( ws, hull, lim );
  return true;
}

/* concavity of the union of a pair of parts. */
static bool _zPH3DDecompEvalPair(_zPH3DDecompWS *ws, _zPH3DDecompPair *pair)
{
  zPH3D hull;
  const zIndexStruct *cell;
  double lim, excess, area;
  int i, k;
  bool ret = false;

  if( !_zPH3DDecompUnionHull( ws, pair->i, pair->j, &hull, &lim ) ) return false;
  pair->vol = zArrayElemNC(&ws->part,pair->i)->vol + zArrayElemNC(&ws->part,pair->j)->vol;
  pair->conc = HUGE_VAL;
  excess = zPH3DVolume( &hull ) - pair->vol;
  area = _zPH3DDecompHullArea( ws, lim );
  if( zPH3DFaceNum(&hull) > 0 ){
    if( excess <= lim ) pair->conc = 0; else
    if( excess <= ws->conc * area ){
      zArraySetSize( &ws->cell, 0 );
      for( k=0; k<2; k++ ){
        cell = &zArrayElemNC(&ws->part,k==0?pair->i:pair->j)->cell;
        for( i=0; i<zArraySize(cell); i++ )
          if( !_zCC3DIndexPush( &ws->cell, zIndexElemNC(cell,i) ) ) goto TERMINATE;
      }
      if( !_zPH3DDecompMeshCreate( ws, &ws->cell ) ||
          ( pair->conc = _zPH3DDecompConcavity( ws, &hull, area, false ) ) < 0 ) goto TERMINATE;
      if( pair->conc > ws->conc ) pair->conc = HUGE_VAL;
    }
  }
  ret = true;
 TERMINATE:
  zPH3DDestroy( &hull );
  return ret;
}

static int _zPH3DDecompPairCmp(const void *p1, const void *p2)
{
  const _zPH3DDecompPair *pair1 = (const _zPH3DDecompPair *)p1;
  const _zPH3DDecompPair *pair2 = (const _zPH3DDecompPair *)p2;

  if( pair1->i != pair2->i ) return pair1->i < pair2->i ? -1 : 1;
  return pair1->j < pair2->j ? -1 : pair1->j > pair2->j ? 1 : 0;
}

/* find pairs of adjacent parts, which share faces of cells. */
static bool _zPH3DDecompFindPair(_zPH3DDecompWS *ws, _zPH3DDecompPairArray *pair)
{
  _zPH3DDecompPair *cp;
  zCC3DFace *f;
  int i, j, n;

  if( !_zPH3DDecompExtend( &ws->cmap, zCC3DCellNum(&ws->cc) ) ) return false;
  for( i=0; i<zArraySize(&ws->part); i++ )
    for( j=0; j<zArraySize(&zArrayElemNC(&ws->part,i)->cell); j++ )
      zIndexSetElemNC( &ws->cmap, zIndexElemNC(&zArrayElemNC(&ws->part,i)->cell,j), i );
  for( i=0; i<zCC3DFaceNum(&ws->cc); i++ ){
    f = zCC3DFace(&ws->cc,i);
    if( f->cell[0] < 0 || f->cell[1] < 0 ) continue;
    j = zIndexElemNC(&ws->cmap,f->cell[0]);
    n = zIndexElemNC(&ws->cmap,f->cell[1]);
    if( j < 0 || n < 0 || j == n ) continue;
    _zCC3DArrayPush( pair, _zPH3DDecompPair, cp );
    if( !cp ) return false;
    cp->i = zMin( j, n );
    cp->j = zMax( j, n );
  }
  if( !_zPH3DDecompFill( &ws->cmap, zArraySize(&ws->cmap), -1 ) ) return false;
  if( zArraySize(pair) == 0 ) return true;
  qsort( zArrayBuf(pair), zArraySize(pair), sizeof(_zPH3DDecompPair), _zPH3DDecompPairCmp );
  for( n=1, i=1; i<zArraySize(pair); i++ )
    if( _zPH3DDecompPairCmp( zArrayElemNC(pair,n-1), zArrayElemNC(pair,i) ) != 0 )
      zCopy( _zPH3DDecompPair, zArrayElemNC(pair,i), zArrayElemNC(pair,n++) );
  zArraySetSize( pair, n );
  for( i=0; i<n; i++ )
    if( !_zPH3DDecompEvalPair( ws, zArrayElemNC(pair,i) ) ) return false;
  return true;
}

/* merge the part j into the part i, and update pairs. */
static bool _zPH3DDecompMergePair(_zPH3DDecompWS *ws, _zPH3DDecompPairArray *pair, int i, int j)
{
  _zPH3DDecompPart *pi, *pj;
  _zPH3DDecompPair *cp;
  zPH3D hull;
  double lim;
  int k, n, o;
  bool *adj, ret = false;

  if( !_zPH3DDecompUnionHull( ws, i, j, &hull, &lim ) ) return false;
  pi = zArrayElemNC(&ws->part,i);
  pj = zArrayElemNC(&ws->part,j);
  zArrayMoveTo( zPH3DVertArray(&hull), zPH3DVertArray(&pi->hull) );
  zArrayMoveTo( zPH3DFaceArray(&hull), zPH3DFaceArray(&pi->hull) );
  zPH3DDestroy( &pj->hull );
  pi->vol += pj->vol;
  pi->lim = lim;
  for( k=0; k<zArraySize(&pj->cell); k++ )
    if( !_zCC3DIndexPush( &pi->cell, zIndexElemNC(&pj->cell,k) ) ) return false;
  zArrayFree( &pj->cell );
  /* parts adjacent to the part i are marked */
  if( !( adj = zAlloc( bool, zArraySize(&ws->part) ) ) ){
    ZALLOCERROR();
    return false;
  }
  for( n=0, k=0; k<zArraySize(pair); k++ ){
    cp = zArrayElemNC(pair,k);
    if( cp->i == i || cp->j == i || cp->i == j || cp->j == j ){
      o = cp->i == i || cp->i == j ? cp->j : cp->i;
      if( o == i || o == j || adj[o] ) continue;
      adj[o] = true;
      cp->i = zMin( i, o );
      cp->j = zMax( i, o );
      if( !_zPH3DDecompEvalPair( ws, cp ) ) goto TERMINATE;
    }
    if( k != n ) zCopy( _zPH3DDecompPair, cp, zArrayElemNC(pair,n) );
    n++;
  }
  zArraySetSize( pair, n );
  ret = true;
 TERMINATE:
  zFree( adj );
  return ret;
}

/* check if a pair of parts is to be merged prior to another. Those with the smaller concavity precede, and
 * the largest does among even ones. */
static bool _zPH3DDecompPairPrecedes(const _zPH3DDecompPair *p1, const _zPH3DDecompPair *p2)
{
  return p1->conc < p2->conc || ( p1->conc == p2->conc && p1->vol > p2->vol );
}

/* merge adjacent parts the concavity of the union of which is within the tolerance. */
static bool _zPH3DDecompMerge(_zPH3DDecompWS *ws)
{
  _zPH3DDecompPairArray pair;
  _zPH3DDecompPair *cp;
  int k, best;
  bool ret = false;

  zArrayInit( &pair );
  if( !_zPH3DDecompFindPair( ws, &pair ) ) goto TERMINATE;
  while( 1 ){
    for( best=-1, k=0; k<zArraySize(&pair); k++ ){
      cp = zArrayElemNC(&pair,k);
      if( cp->conc < HUGE_VAL && ( best < 0 || _zPH3DDecompPairPrecedes( cp, zArrayElemNC(&pair,best) ) ) ) best = k;
    }
    if( best < 0 ) break;
    cp = zArrayElemNC(&pair,best);
    if( !_zPH3DDecompMergePair( ws, &pair, cp->i, cp->j ) ) goto TERMINATE;
  }
  ret = true;
 TERMINATE:
  zArrayFree( &pair );
  return ret;
}

/* convert a polyhedron to cells, and find reflex edges of it. */
static bool _zPH3DDecompCreate(_zPH3DDecompWS *ws, const zPH3D *ph, double tol)
{
  zAABox3D box;
  double area = 0;
  int i;

  if( !zCC3DFromPH3D( &ws->cc, ph ) ) return false;
  for( i=0; i<zPH3DFaceNum(ph); i++ ) area += zTri3DArea( zPH3DFace(ph,i) );
  /* the volume is inconsistent if the polyhedron intersects itself */
  if( fabs( zCC3DVolume( &ws->cc ) - zPH3DVolume( ph ) ) > _ZEO_PH3D_DECOMP_RTOL * ws->cc.tol * area ){
    ZRUNERROR( ZEO_ERR_PH_SELFINTERSECT );
    return false;
  }
  zPH3DAABB( ph, &box );
  zAABox3DCenter( &box, &ws->center );
  if( tol > 0 )
    ws->conc = 0.5 * tol * zMax3( box.max.c.x - box.min.c.x, box.max.c.y - box.min.c.y, box.max.c.z - box.min.c.z );
  return _zPH3DDecompFindEdge( ws, ph ) && _zPH3DDecompUnifyPlane( ws, zVec3DDist( &box.min, &box.max ) );
}

/* move the convex hull of a part to a polyhedron, where redundant vertices are removed. */
static void _zPH3DDecompToPH3D(_zPH3DDecompWS *ws, _zPH3DDecompPart *part, zPH3D *ph)
{
  zVec3DData data;
  double tol;

  tol = zMax( _ZEO_PH3D_DECOMP_SIMPLIFY_RATIO * ws->conc, _ZEO_PH3D_DECOMP_SIMPLIFY_RTOL * ws->cc.tol );
  zVec3DDataAssignArrayDirect( &data, zPH3DVertBuf(&part->hull), zPH3DVertNum(&part->hull) );
  if( !zVec3DDataConvexHullSimplify( &data, ph, tol ) || zPH3DVolume( ph ) <= part->lim ){
    /* too thin to be simplified */
    zPH3DDestroy( ph );
    zArrayMoveTo( zPH3DVertArray(&part->hull), zPH3DVertArray(ph) );
    zArrayMoveTo( zPH3DFaceArray(&part->hull), zPH3DFaceArray(ph) );
  }
  zVec3DDataDestroy( &data );
}

/* convert convex parts to a list of polyhedra, where degenerate ones are omitted. */
static bool _zPH3DDecompToList(_zPH3DDecompWS *ws, zPH3DList *list)
{
  _zPH3DDecompPart *part;
  zPH3DListCell *cp;
  int i;

  for( i=0; i<zArraySize(&ws->part); i++ ){
    part = zArrayElemNC(&ws->part,i);
    if( zPH3DFaceNum(&part->hull) == 0 || zPH3DVolume( &part->hull ) <= part->lim ) continue;
    if( !( cp = zAlloc( zPH3DListCell, 1 ) ) ){
      ZALLOCERROR();
      return false;
    }
    zPH3DInit( &cp->data );
    _zPH3DDecompToPH3D( ws, part, &cp->data );
    zListInsertHead( list, cp );
  }
  return true;
}

/* convex decomposition of a 3D polyhedron. */
bool zPH3DConvexDecomp(const zPH3D *ph, zPH3DList *list, double tol)
{
  _zPH3DDecompWS ws;
  bool ret;

  zListInit( list );
  _zPH3DDecompWSInit( &ws );
  ret = _zPH3DDecompCreate( &ws, ph, tol ) && _zPH3DDecompDivideAll( &ws ) &&
        _zPH3DDecompMerge( &ws ) && _zPH3DDecompToList( &ws, list );
  if( !ret ) zPH3DListDestroy( list );
  _zPH3DDecompWSDestroy( &ws );
  return ret;
}
