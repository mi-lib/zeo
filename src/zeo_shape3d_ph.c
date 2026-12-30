/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_shape3d_ph - 3D shapes: polyhedron (for class abstraction).
 */

#include <zeo/zeo_shape3d.h>

/* conversion of a polyhedron to a NURBS surface
 *
 * The faces are connected into a strip, which is a sequence of pairs of vertices. The bilinear patch
 * between two successive pairs (p1,q1) and (p2,q2) is a triangle if p1=q1 or p2=q2, and is a line segment
 * without area if the both are satisfied or the pairs share the vertices.
 * From a vertex a, a face abc is covered by a pair (c,b) next to (a,a), and the adjacent face cbd is also
 * covered by the next pair (d,d). If no faces are left around the current vertex, the strip goes along
 * edges to the nearest vertex that belongs to a face which is not covered yet.
 */

typedef struct{
  const zPH3D *ph;
  int *head;    /* heads of the lists of faces around vertices */
  int *list;    /* lists of faces around vertices */
  bool *done;   /* flags to check if faces are already covered */
  int *prev;    /* previous vertices on the path */
  int *queue;   /* queue for the breadth-first search */
  int (*strip)[2]; /* pairs of vertices */
  int size;     /* number of pairs */
  int capacity; /* maximum number of pairs that can be stored */
} _zPH3DStrip;

/* identifier of the j-th vertex of the i-th face. */
static int _zPH3DStripFaceVertID(const _zPH3DStrip *strip, int i, int j)
{
  return (int)( zPH3DFaceVert(strip->ph,i,j) - zPH3DVertBuf(strip->ph) );
}

/* destroy a strip. */
static void _zPH3DStripDestroy(_zPH3DStrip *strip)
{
  free( strip->head );
  free( strip->list );
  free( strip->done );
  free( strip->prev );
  free( strip->queue );
  free( strip->strip );
}

/* create an empty strip and the lists of faces around vertices. */
static bool _zPH3DStripCreate(_zPH3DStrip *strip, const zPH3D *ph)
{
  int i, j, nv, nf;

  nv = zPH3DVertNum( ph );
  nf = zPH3DFaceNum( ph );
  if( nv <= 0 || nf <= 0 ){
    ZRUNERROR( ZEO_ERR_PH_EMPTY );
    return false;
  }
  strip->ph = ph;
  strip->head = zAlloc( int, nv + 2 );
  strip->list = zAlloc( int, nf * 3 );
  strip->done = zAlloc( bool, nf );
  strip->prev = zAlloc( int, nv );
  strip->queue = zAlloc( int, nv );
  strip->strip = NULL;
  strip->size = strip->capacity = 0;
  if( !strip->head || !strip->list || !strip->done || !strip->prev || !strip->queue ){
    ZALLOCERROR();
    _zPH3DStripDestroy( strip );
    return false;
  }
  for( i=0; i<nf; i++ )
    for( j=0; j<3; j++ )
      strip->head[_zPH3DStripFaceVertID(strip,i,j)+2]++;
  for( i=2; i<nv+2; i++ )
    strip->head[i] += strip->head[i-1];
  for( i=0; i<nf; i++ )
    for( j=0; j<3; j++ )
      strip->list[strip->head[_zPH3DStripFaceVertID(strip,i,j)+1]++] = i;
  for( i=0; i<nv; i++ )
    strip->prev[i] = -1;
  return true;
}

/* add a pair of vertices to a strip. */
static bool _zPH3DStripAdd(_zPH3DStrip *strip, int v1, int v2)
{
  int (*buf)[2];
  int capacity;

  if( strip->size == strip->capacity ){
    capacity = strip->capacity == 0 ? 2 * zPH3DFaceNum(strip->ph) + 2 : strip->capacity * 2;
    if( !( buf = (int (*)[2])realloc( strip->strip, sizeof(*buf)*capacity ) ) ){
      ZALLOCERROR();
      return false;
    }
    strip->strip = buf;
    strip->capacity = capacity;
  }
  strip->strip[strip->size][0] = v1;
  strip->strip[strip->size][1] = v2;
  strip->size++;
  return true;
}

/* find a face around a vertex which is not covered yet. */
static int _zPH3DStripFindFace(const _zPH3DStrip *strip, int v)
{
  int i;

  for( i=strip->head[v]; i<strip->head[v+1]; i++ )
    if( !strip->done[strip->list[i]] ) return strip->list[i];
  return -1;
}

/* find a face which is not covered yet and includes an edge from a vertex to another. The remaining
 * vertex of the face is stored in v3. */
static int _zPH3DStripFindAdjacentFace(const _zPH3DStrip *strip, int v1, int v2, int *v3)
{
  int i, j, f;

  for( i=strip->head[v1]; i<strip->head[v1+1]; i++ ){
    if( strip->done[( f = strip->list[i] )] ) continue;
    for( j=0; j<3; j++ )
      if( _zPH3DStripFaceVertID(strip,f,j) == v1 && _zPH3DStripFaceVertID(strip,f,(j+1)%3) == v2 ){
        *v3 = _zPH3DStripFaceVertID(strip,f,(j+2)%3);
        return f;
      }
  }
  return -1;
}

/* extend a strip along edges from a vertex to the nearest one that belongs to a face which is not
 * covered yet. The goal is returned, and the face is stored in face. */
static int _zPH3DStripMove(_zPH3DStrip *strip, int start, int *face)
{
  int i, j, v, vn, next, qh = 0, qt = 0, size;

  strip->queue[qt++] = start;
  strip->prev[start] = start;
  for( *face=-1; qh<qt; qh++ ){
    v = strip->queue[qh];
    if( ( *face = _zPH3DStripFindFace( strip, v ) ) >= 0 ) break;
    for( i=strip->head[v]; i<strip->head[v+1]; i++ )
      for( j=0; j<3; j++ ){
        vn = _zPH3DStripFaceVertID( strip, strip->list[i], j );
        if( strip->prev[vn] >= 0 ) continue;
        strip->prev[vn] = v;
        strip->queue[qt++] = vn;
      }
  }
  if( *face < 0 ){
    ZRUNERROR( ZEO_ERR_PH_NOTCONNECTED );
    return -1;
  }
  /* add vertices on the path from the goal to the start, and reverse them */
  size = strip->size;
  for( next=v; next!=start; next=strip->prev[next] )
    if( !_zPH3DStripAdd( strip, next, next ) ) return -1;
  for( i=size, j=strip->size-1; i<j; i++, j-- ){
    zSwap( int, strip->strip[i][0], strip->strip[j][0] );
    zSwap( int, strip->strip[i][1], strip->strip[j][1] );
  }
  for( i=0; i<qt; i++ ) /* reset only the visited vertices */
    strip->prev[strip->queue[i]] = -1;
  return v;
}

/* connect all faces of a polyhedron into a strip. */
static bool _zPH3DStripConnect(_zPH3DStrip *strip)
{
  int v, v1, v2, v3 = 0, f, j, rest;

  v = _zPH3DStripFaceVertID( strip, 0, 0 );
  if( !_zPH3DStripAdd( strip, v, v ) ) return false;
  for( rest=zPH3DFaceNum(strip->ph); rest>0; ){
    if( ( v = _zPH3DStripMove( strip, v, &f ) ) < 0 ) return false;
    for( j=0; _zPH3DStripFaceVertID(strip,f,j)!=v; j++ );
    v1 = _zPH3DStripFaceVertID( strip, f, (j+1)%3 );
    v2 = _zPH3DStripFaceVertID( strip, f, (j+2)%3 );
    strip->done[f] = true;
    rest--;
    if( !_zPH3DStripAdd( strip, v2, v1 ) ) return false;
    if( ( f = _zPH3DStripFindAdjacentFace( strip, v2, v1, &v3 ) ) >= 0 ){
      strip->done[f] = true;
      rest--;
      v = v3;
    } else
      v = v1;
    if( !_zPH3DStripAdd( strip, v, v ) ) return false;
  }
  return true;
}

/* convert a polyhedron to a NURBS surface. */
zNURBS3D *zPH3DToNURBS(const zPH3D *ph, zNURBS3D *nurbs)
{
  _zPH3DStrip strip;
  int i, j;

  zNURBS3DInit( nurbs );
  if( !_zPH3DStripCreate( &strip, ph ) ) return NULL;
  if( _zPH3DStripConnect( &strip ) && zNURBS3DAlloc( nurbs, 2, strip.size, 1, 1 ) ){
    for( i=0; i<strip.size; i++ )
      for( j=0; j<2; j++ )
        zNURBS3DSetCP( nurbs, j, i, zPH3DVert(ph,strip.strip[i][j]) );
    zNURBS3DSetSlice( nurbs, 1, strip.size - 1 );
  }
  _zPH3DStripDestroy( &strip );
  return zNURBS3DCPNum(nurbs,1) > 0 ? nurbs : NULL;
}

/* methods for abstraction of zPH3D */

static void *_zShape3DPHInit(void *body){
  return zPH3DInit( (zPH3D*)body ); }
static void *_zShape3DPHAlloc(void){
  zPH3D *ph;
  if( !( ph = zAlloc( zPH3D, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  return ph;
}
static void *_zShape3DPHClone(const void *src){
  zPH3D *cln;
  if( !( cln = (zPH3D*)_zShape3DPHAlloc() ) ) return NULL;
  if( !zPH3DClone( (const zPH3D*)src, cln ) ) zFree( cln );
  return cln; }
static void *_zShape3DPHMirror(const void *src, zAxis axis){
  zPH3D *mrr;
  if( !( mrr = (zPH3D*)_zShape3DPHAlloc() ) ) return NULL;
  if( !zPH3DMirror( (const zPH3D*)src, mrr, axis ) ) zFree( mrr );
  return mrr; }
static void _zShape3DPHDestroy(void *body){
  zPH3DDestroy( (zPH3D*)body ); }
static void *_zShape3DPHXform(const void *src, const zFrame3D *f, void *dest){
  return zPH3DXform( (const zPH3D*)src, f, (zPH3D*)dest ); }
static void *_zShape3DPHXformInv(const void *src, const zFrame3D *f, void *dest){
  return zPH3DXformInv( (const zPH3D*)src, f, (zPH3D*)dest ); }
static double _zShape3DPHClosest(const void *body, const zVec3D *p, zVec3D *cp){
  return zPH3DClosest( (const zPH3D*)body, p, cp ); }
static double _zShape3DPHSignedClosest(const void *body, const zVec3D *p, zVec3D *cp){
  return zPH3DSignedClosest( (const zPH3D*)body, p, cp ); }
static double _zShape3DPHDistFromPoint(const void *body, const zVec3D *p){
  return zPH3DDistFromPoint( (const zPH3D*)body, p ); }
static double _zShape3DPHSignedDistFromPoint(const void *body, const zVec3D *p){
  return zPH3DSignedDistFromPoint( (const zPH3D*)body, p ); }
static bool _zShape3DPHPointIsInside(const void *body, const zVec3D *p, double margin){
  return zPH3DPointIsInside( (const zPH3D*)body, p, margin ); }
static double _zShape3DPHVolume(const void *body){
  return zPH3DVolume( (const zPH3D*)body ); }
static zVec3D *_zShape3DPHBarycenter(const void *body, zVec3D *c){
  return zPH3DBarycenter( (const zPH3D*)body, c ); }
static zMat3D *_zShape3DPHBaryInertiaMass(const void *body, double mass, zMat3D *i){
  return zPH3DBaryInertiaMass( (const zPH3D*)body, mass, i ); }
static zMat3D *_zShape3DPHBaryInertia(const void *body, double density, zMat3D *i){
  return zPH3DBaryInertia( (const zPH3D*)body, density, i ); }
static zPH3D *_zShape3DPHToPH(const void *body, zPH3D *ph){
  return zPH3DClone( (zPH3D*)body, ph ); }
static zNURBS3D *_zShape3DPHToNURBS(const void *body, zNURBS3D *nurbs){
  return zPH3DToNURBS( (const zPH3D*)body, nurbs ); }
static void *_zShape3DPHFromZTK(void *body, ZTK *ztk){
  return zPH3DFromZTK( (zPH3D*)body, ztk ); }
static void _zShape3DPHFPrintZTK(FILE *fp, const void *body){
  zPH3DFPrintZTK( fp, (const zPH3D*)body ); }

zShape3DCom zeo_shape3d_ph_com = {
  "polyhedron",
  _zShape3DPHInit,
  _zShape3DPHAlloc,
  _zShape3DPHClone,
  _zShape3DPHMirror,
  _zShape3DPHDestroy,
  _zShape3DPHXform,
  _zShape3DPHXformInv,
  _zShape3DPHClosest,
  _zShape3DPHSignedClosest,
  _zShape3DPHDistFromPoint,
  _zShape3DPHSignedDistFromPoint,
  _zShape3DPHPointIsInside,
  _zShape3DPHVolume,
  _zShape3DPHBarycenter,
  _zShape3DPHBaryInertiaMass,
  _zShape3DPHBaryInertia,
  _zShape3DPHToPH,
  _zShape3DPHToNURBS,
  _zShape3DPHFromZTK,
  _zShape3DPHFPrintZTK,
};

/* allocate memory for a polyhedron stored in a 3D shape. */
zShape3D *zShape3DPHAlloc(zShape3D *shape, int num_vert, int num_face)
{
  zShape3DInit( shape );
  if( !( shape->body = _zShape3DPHAlloc() ) ) return NULL;
  if( !zPH3DAlloc( zShape3DPH(shape), num_vert, num_face ) ){
    zFree( shape->body );
    return NULL;
  }
  shape->com = &zeo_shape3d_ph_com;
  return shape;
}
