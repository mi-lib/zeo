/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_ph3d - polyhedron.
 */

#include <zeo/zeo_ph3d.h>
#include <zeo/zeo_vec2d.h>

/* initialize a 3D polyhedron. */
zPH3D *zPH3DInit(zPH3D *ph)
{
  zArrayInit( zPH3DVertArray(ph) );
  zArrayInit( zPH3DFaceArray(ph) );
  return ph;
}

/* allocate vertices of a 3D polyhedron. */
bool zPH3DAllocVert(zPH3D *ph, int num_vert)
{
  zArrayAlloc( zPH3DVertArray(ph), zVec3D, num_vert );
  return zPH3DVertNum(ph) == num_vert;
}

/* allocate faces of a 3D polyhedron. */
bool zPH3DAllocFace(zPH3D *ph, int num_face)
{
  zArrayAlloc( zPH3DFaceArray(ph), zTri3D, num_face );
  return zPH3DFaceNum(ph) == num_face;
}

/* allocate a 3D polyhedron. */
zPH3D *zPH3DAlloc(zPH3D *ph, int num_vert, int num_face)
{
  zPH3DInit( ph );
  if( num_vert > 0 ){ /* vertices */
    if( !zPH3DAllocVert( ph, num_vert ) ) goto ZPH3DALLOC_ERROR;
  }
  if( num_face > 0 ){ /* faces */
    if( !zPH3DAllocFace( ph, num_face ) ) goto ZPH3DALLOC_ERROR;
  }
  return ph;

 ZPH3DALLOC_ERROR:
  ZALLOCERROR();
  zPH3DDestroy( ph );
  return NULL;
}

/* destroy a 3D polyhedron. */
void zPH3DDestroy(zPH3D *ph)
{
  if( !ph ) return;
  zFree( zPH3DVertBuf(ph) );
  zFree( zPH3DFaceBuf(ph) );
  zPH3DInit( ph );
}

/* clone a 3D polyhedron. */
zPH3D *zPH3DClone(const zPH3D *src, zPH3D *dest)
{
  int i;

  if( !zPH3DAlloc( dest, zPH3DVertNum(src), zPH3DFaceNum(src) ) )
    return NULL;
  for( i=0; i<zPH3DVertNum(src); i++ )
    zVec3DCopy( zPH3DVert(src,i), zPH3DVert(dest,i) );
  for( i=0; i<zPH3DFaceNum(src); i++ )
    zTri3DCreate( zPH3DFace(dest,i),
      zPH3DVert(dest,zPH3DFaceVert(src,i,0)-zPH3DVertBuf(src)),
      zPH3DVert(dest,zPH3DFaceVert(src,i,1)-zPH3DVertBuf(src)),
      zPH3DVert(dest,zPH3DFaceVert(src,i,2)-zPH3DVertBuf(src)) );
  return dest;
}

/* mirror a 3D polyhedron. */
zPH3D *zPH3DMirror(const zPH3D *src, zPH3D *dest, zAxis axis)
{
  int i;

  if( axis != zX && axis != zY && axis != zZ ){
    ZRUNERROR( ZEO_ERR_INVALID_AXIS, axis );
    return NULL;
  }
  if( !zPH3DClone( src, dest ) ) return NULL;
  for( i=0; i<zPH3DVertNum(dest); i++ )
    zPH3DVert(dest,i)->e[(int)axis] *= -1;
  for( i=0; i<zPH3DFaceNum(dest); i++ ){
    zSwap( zVec3D*, zPH3DFaceVert(dest,i,1), zPH3DFaceVert(dest,i,2) );
    zVec3DRevDRC( zPH3DFaceNorm(dest,i) );
    zTri3DCalcNorm( zPH3DFace(dest,i) );
  }
  return dest;
}

/* directly scale a 3D polyhedron. */
zPH3D *zPH3DScaleDRC(zPH3D *ph, double scale)
{
  int i;

  for( i=0; i<zPH3DVertNum(ph); i++ )
    zVec3DMulDRC( zPH3DVert(ph,i), scale );
  return ph;
}

/* scale a 3D polyhedron. */
zPH3D *zPH3DScale(const zPH3D *src, zPH3D *dest, double scale)
{
  if( !zPH3DClone( src, dest ) ) return NULL;
  return zPH3DScaleDRC( dest, scale );
}

/* directly flip all faces of a 3D polyhedron. */
zPH3D *zPH3DFlipDRC(zPH3D *ph)
{
  int i;

  for( i=0; i<zPH3DFaceNum(ph); i++ )
    zTri3DFlipDRC( zPH3DFace(ph,i) );
  return ph;
}

/* flip all faces of a 3D polyhedron. */
zPH3D *zPH3DFlip(const zPH3D *src, zPH3D *dest)
{
  if( !zPH3DClone( src, dest ) ) return NULL;
  return zPH3DFlipDRC( dest );
}

/* indices of vertices of a 3D polyhedron after merging those within a tolerance, which are registered
 * to a tree. */
static bool _zPH3DMergeVertIndex(const zPH3D *ph, double tol, zVec3DTree *tree, int index[])
{
  zVec3DTree *node;
  int i;

  for( i=0; i<zPH3DVertNum(ph); i++ ){
    if( !( zVec3DTreeNN( tree, zPH3DVert(ph,i), &node ) <= tol ) &&
        !( node = zVec3DTreeAddPoint( tree, zPH3DVert(ph,i) ) ) ) return false;
    index[i] = node->data.id;
  }
  return true;
}

/* merge vertices of a 3D polyhedron at the same position. */
zPH3D *zPH3DMergeVert(const zPH3D *src, zPH3D *dest, double tol)
{
  zVec3DTree tree;
  int *index, *face, i, j, n;
  zPH3D *ret = NULL;

  zPH3DInit( dest );
  if( zPH3DVertNum(src) == 0 ) return dest;
  zVec3DTreeInit( &tree );
  index = zAlloc( int, zPH3DVertNum(src) );
  face = zAlloc( int, 3*zPH3DFaceNum(src)+1 );
  if( !index || !face ){
    ZALLOCERROR();
    goto TERMINATE;
  }
  if( !_zPH3DMergeVertIndex( src, tol, &tree, index ) ) goto TERMINATE;
  for( n=0, i=0; i<zPH3DFaceNum(src); i++ ){
    for( j=0; j<3; j++ )
      face[3*n+j] = index[zPH3DFaceVert(src,i,j)-zPH3DVertBuf(src)];
    if( face[3*n] != face[3*n+1] && face[3*n+1] != face[3*n+2] && face[3*n+2] != face[3*n] ) n++;
  }
  if( !zVec3DTreeToArray( &tree, zPH3DVertArray(dest) ) || ( n > 0 && !zPH3DAllocFace( dest, n ) ) ){
    zPH3DDestroy( dest );
    goto TERMINATE;
  }
  for( i=0; i<n; i++ )
    zTri3DCreate( zPH3DFace(dest,i),
      zPH3DVert(dest,face[3*i]), zPH3DVert(dest,face[3*i+1]), zPH3DVert(dest,face[3*i+2]) );
  ret = dest;
 TERMINATE:
  zVec3DTreeDestroy( &tree );
  zFree( index );
  zFree( face );
  return ret;
}

/* directly merge vertices of a 3D polyhedron at the same position. */
zPH3D *zPH3DMergeVertDRC(zPH3D *ph, double tol)
{
  zPH3D tmp;

  if( !zPH3DMergeVert( ph, &tmp, tol ) ) return NULL;
  zArrayMoveTo( zPH3DVertArray(&tmp), zPH3DVertArray(ph) );
  zArrayMoveTo( zPH3DFaceArray(&tmp), zPH3DFaceArray(ph) );
  return ph;
}

/* transform coordinates of vertices of a 3D polyhedron. */
zPH3D *zPH3DXform(const zPH3D *src, const zFrame3D *frame, zPH3D *dest)
{
  int i;

  for( i=0; i<zPH3DVertNum(dest); i++ )
    zXform3D( frame, zPH3DVert(src,i), zPH3DVert(dest,i) );
  for( i=0; i<zPH3DFaceNum(dest); i++ )
    zTri3DCalcNorm( zPH3DFace(dest,i) );
  return dest;
}

/* inversely transforms coordinates of vertices of a 3D polyhedron. */
zPH3D *zPH3DXformInv(const zPH3D *src, const zFrame3D *frame, zPH3D *dest)
{
  int i;

  for( i=0; i<zPH3DVertNum(dest); i++ )
    zXform3DInv( frame, zPH3DVert(src,i), zPH3DVert(dest,i) );
  for( i=0; i<zPH3DFaceNum(dest); i++ )
    zTri3DCalcNorm( zPH3DFace(dest,i) );
  return dest;
}

/* find the contiguous vertex of a 3D polyhedron to a point. */
const zVec3D *zPH3DContigVert(const zPH3D *ph, const zVec3D *point, double *distance)
{
  int i;
  zVec3D *v, *nv;
  double _d, dist_min;

  if( !distance ) distance = &_d;
  if( zPH3DVertNum(ph) == 0 ){
    *distance = HUGE_VAL;
    return NULL;
  }
  v = zPH3DVert(ph,0);
  dist_min = zVec3DDist( point, v );
  for( i=1; i<zPH3DVertNum(ph); i++ ){
    if( ( *distance = zVec3DDist( ( nv = zPH3DVert(ph,i) ), point ) ) < dist_min ){
      v = nv;
      dist_min = *distance;
    }
  }
  *distance = dist_min;
  return v;
}

/* signed solid angle of a triangle seen from a point, the sign of which depends on the side of the
 * triangle on which the point lies, by the formula of A. Van Oosterom and J. Strackee (1983). */
static double _zPH3DSolidAngle(const zTri3D *tri, const zVec3D *point)
{
  zVec3D a, b, c, bc;
  double la, lb, lc;

  _zVec3DSub( zTri3DVert(tri,0), point, &a );
  _zVec3DSub( zTri3DVert(tri,1), point, &b );
  _zVec3DSub( zTri3DVert(tri,2), point, &c );
  la = _zVec3DNorm( &a );
  lb = _zVec3DNorm( &b );
  lc = _zVec3DNorm( &c );
  _zVec3DOuterProd( &b, &c, &bc );
  return 2 * atan2( _zVec3DInnerProd( &a, &bc ),
    la*lb*lc + _zVec3DInnerProd( &a, &b )*lc + _zVec3DInnerProd( &b, &c )*la + _zVec3DInnerProd( &c, &a )*lb );
}

/* check if a point is inside of a closed polyhedron by the winding number, namely, the sum of the
 * solid angles of the faces divided by 4 pi, which is 1 (or -1 if the faces are reversed) inside and
 * 0 outside. It works also for a non-convex polyhedron. */
static bool _zPH3DWindingIsInside(const zPH3D *ph, const zVec3D *point)
{
  double omega = 0;
  int i;

  for( i=0; i<zPH3DFaceNum(ph); i++ )
    omega += _zPH3DSolidAngle( zPH3DFace(ph,i), point );
  return fabs( omega ) > zPIx2;
}

/* the closest point on the boundary of a 3D polyhedron. */
double zPH3DBoundaryClosest(const zPH3D *ph, const zVec3D *point, zVec3D *closestpoint)
{
  int i;
  zVec3D cp;
  double dist, dist_min = HUGE_VAL;

  zVec3DCopy( point, closestpoint ); /* in case of no faces */
  for( i=0; i<zPH3DFaceNum(ph); i++ )
    if( ( dist = zTri3DClosest( zPH3DFace(ph,i), point, &cp ) ) < dist_min ){
      zVec3DCopy( &cp, closestpoint );
      dist_min = dist;
    }
  return dist_min;
}

/* the closest point to a 3D polyhedron. */
double zPH3DClosest(const zPH3D *ph, const zVec3D *point, zVec3D *closestpoint)
{
  zVec3DCopy( point, closestpoint );
  if( zPH3DFaceNum(ph) == 0 ){
    ZRUNWARN( ZEO_ERR_NOFACE );
    return 0;
  }
  if( _zPH3DWindingIsInside( ph, point ) ) return 0;
  return zPH3DBoundaryClosest( ph, point, closestpoint );
}

/* distance from a point to a 3D polyhedron. */
double zPH3DDistFromPoint(const zPH3D *ph, const zVec3D *point)
{
  zVec3D cp;
  return zPH3DClosest( ph, point, &cp );
}

/* the signed closest point to a 3D polyhedron. */
double zPH3DSignedClosest(const zPH3D *ph, const zVec3D *point, zVec3D *closestpoint)
{
  double d;

  d = zPH3DBoundaryClosest( ph, point, closestpoint );
  return _zPH3DWindingIsInside( ph, point ) ? -d : d;
}

/* signed distance from a point to a 3D polyhedron. */
double zPH3DSignedDistFromPoint(const zPH3D *ph, const zVec3D *point)
{
  zVec3D cp;
  return zPH3DSignedClosest( ph, point, &cp );
}

/* check if a point is inside of a polyhedron. */
bool zPH3DPointIsInside(const zPH3D *ph, const zVec3D *point, double margin)
{
  zVec3D cp;

  if( zPH3DFaceNum(ph) == 0 ) return false;
  /* the signed distance from the boundary, which is negative inside, is compared with the margin. */
  if( _zPH3DWindingIsInside( ph, point ) )
    return margin > 0 || zPH3DBoundaryClosest( ph, point, &cp ) > -margin;
  return margin > 0 && zPH3DBoundaryClosest( ph, point, &cp ) < margin;
}

/* number of cells of the grid in a polyhedron to measure volumes */
#define ZEO_PH3D_FILL_CELL_NUM     12000
/* maximum number of cells of the whole grid */
#define ZEO_PH3D_FILL_CELL_NUM_MAX 4000000
/* number of variations of displacements of representative points in cells */
#define ZEO_PH3D_FILL_SHIFT_NUM    4093
/* ratio of radii of successive candidates of spheres at the same center */
#define ZEO_PH3D_FILL_RADIUS_RATIO 0.8
/* weights of the overlapping volume and the volume that sticks out against the newly filled volume */
#define ZEO_PH3D_FILL_WEIGHT_OVERLAP     0.3
#define ZEO_PH3D_FILL_WEIGHT_OVERLAP_MIN 0.01
#define ZEO_PH3D_FILL_WEIGHT_OUT         0.3

/* candidate of a sphere to fill a polyhedron */
typedef struct{
  int i[3];      /* indices of the cell at the center */
  double radius; /* radius */
  double gain;   /* the latest gain or the upper limit of it, which never increases by adding other spheres */
} _zPH3DFillCandidate;

/* bounding sphere of a face */
typedef struct{
  zVec3D center;
  double radius;
} _zPH3DFillFaceBall;

/* a grid of cubic cells over a polyhedron. The volume is measured by counting representative points of
 * cells, each of which is shifted from the center of the cell differently, since faces of a polyhedron
 * parallel to the grid would cause a large error otherwise. */
typedef struct{
  const zPH3D *ph;
  double h;       /* edge length of a cell */
  zVec3D org;     /* center of the first cell */
  int size[3];    /* number of cells in each direction */
  int total;      /* total number of cells */
  int inside_num; /* number of the representative points inside of the polyhedron */
  int center_num; /* number of the centers of cells inside of the polyhedron */
  int filled_num; /* number of the representative points filled with spheres */
  float *depth;   /* depths of the centers of cells, which are zero outside */
  int *count;     /* numbers of spheres that cover the representative points, -1 outside */
  zVec3D *shift;  /* displacements of representative points */
  int *face;      /* indices of faces */
  _zPH3DFillFaceBall *ball;
} _zPH3DFillGrid;

#define _zPH3DFillGridIndex(grid,i,j,k) ( ( (i) * (grid)->size[1] + (j) ) * (grid)->size[2] + (k) )

/* displacement of the representative point of a cell from the center of the cell. */
#define _zPH3DFillGridShift(grid,index) ( &(grid)->shift[(index)%ZEO_PH3D_FILL_SHIFT_NUM] )

/* create displacements of representative points by an additive recurrence. */
static void _zPH3DFillGridInitShift(_zPH3DFillGrid *grid)
{
  const double step[] = { 0.8191725133961645, 0.6710436067037893, 0.5497004779019703 };
  double s;
  int i, j;

  for( i=0; i<ZEO_PH3D_FILL_SHIFT_NUM; i++ )
    for( j=0; j<3; j++ ){
      s = step[j] * i;
      grid->shift[i].e[j] = grid->h * ( s - floor(s) - 0.5 );
    }
}

/* free memory of a grid. */
static void _zPH3DFillGridDestroy(_zPH3DFillGrid *grid)
{
  free( grid->depth );
  free( grid->count );
  free( grid->shift );
  free( grid->face );
  free( grid->ball );
}

/* the closest face to a point out of listed ones, which is moved to the head of the list. */
static double _zPH3DFillGridClosest(_zPH3DFillGrid *grid, int face_num, const zVec3D *point)
{
  zVec3D cp;
  _zPH3DFillFaceBall *ball;
  double d, r, dist_min = HUGE_VAL;
  int i, i_min = 0;

  for( i=0; i<face_num; i++ ){
    ball = &grid->ball[grid->face[i]];
    r = dist_min + ball->radius;
    if( zVec3DSqrDist( &ball->center, point ) >= r * r ) continue;
    if( ( d = zTri3DClosest( zPH3DFace(grid->ph,grid->face[i]), point, &cp ) ) < dist_min ){
      dist_min = d;
      i_min = i;
    }
  }
  zSwap( int, grid->face[0], grid->face[i_min] );
  return dist_min;
}

/* find depths of a block of cells recursively. The first face_num faces of the list are those that are
 * possibly the closest to a point in the block. The order of them is changed. side is positive if the
 * whole block is known to be inside of the polyhedron, or zero if it is unknown. */
static void _zPH3DFillGridSetBlock(_zPH3DFillGrid *grid, const int begin[], const int size[], int face_num, int side)
{
  zVec3D center, point;
  _zPH3DFillFaceBall *ball;
  double dist, radius, r;
  int i, axis, index, next_begin[3], next_size[3];

  for( radius=0, axis=0, i=0; i<3; i++ ){
    center.e[i] = grid->org.e[i] + grid->h * ( begin[i] + 0.5 * ( size[i] - 1 ) );
    radius += zSqr( size[i] );
    if( size[i] > size[axis] ) axis = i;
  }
  radius = 0.5 * grid->h * sqrt( radius );
  dist = _zPH3DFillGridClosest( grid, face_num, &center );
  if( side == 0 && dist > radius ){
    if( !_zPH3DWindingIsInside( grid->ph, &center ) ) return;
    side = 1;
  }
  if( size[axis] == 1 ){
    index = _zPH3DFillGridIndex( grid, begin[0], begin[1], begin[2] );
    if( side > 0 || _zPH3DWindingIsInside( grid->ph, &center ) ){
      grid->depth[index] = dist;
      grid->center_num++;
    }
    zVec3DAdd( &center, _zPH3DFillGridShift(grid,index), &point );
    r = zVec3DDist( &point, &center );
    if( side > 0 || ( r < dist ? grid->depth[index] > 0 : _zPH3DWindingIsInside( grid->ph, &point ) ) ){
      grid->count[index] = 0;
      grid->inside_num++;
    }
    return;
  }
  for( index=0, i=0; i<face_num; i++ ){ /* faces possibly the closest to a point in the block */
    ball = &grid->ball[grid->face[i]];
    r = dist + 2 * radius + ball->radius;
    if( zVec3DSqrDist( &ball->center, &center ) > r * r ) continue;
    zSwap( int, grid->face[index], grid->face[i] );
    index++;
  }
  for( i=0; i<3; i++ ){
    next_begin[i] = begin[i];
    next_size[i] = size[i];
  }
  next_size[axis] = size[axis] / 2;
  _zPH3DFillGridSetBlock( grid, next_begin, next_size, index, side );
  next_begin[axis] += next_size[axis];
  next_size[axis] = size[axis] - next_size[axis];
  _zPH3DFillGridSetBlock( grid, next_begin, next_size, index, side );
}

/* create a grid over a polyhedron. */
static bool _zPH3DFillGridCreate(_zPH3DFillGrid *grid, const zPH3D *ph, const zAABox3D *box, double volume)
{
  const int begin[] = { 0, 0, 0 };
  double total;
  int i, j;

  grid->ph = ph;
  for( grid->h = pow( volume / ZEO_PH3D_FILL_CELL_NUM, 1.0/3 ); ; grid->h *= 1.1 ){
    for( total=1, i=0; i<3; i++ )
      total *= ceil( ( box->max.e[i] - box->min.e[i] ) / grid->h );
    if( total <= ZEO_PH3D_FILL_CELL_NUM_MAX ) break;
  }
  for( grid->total=1, i=0; i<3; i++ ){
    grid->size[i] = ceil( ( box->max.e[i] - box->min.e[i] ) / grid->h );
    grid->total *= grid->size[i];
    grid->org.e[i] = 0.5 * ( box->min.e[i] + box->max.e[i] - grid->h * ( grid->size[i] - 1 ) );
  }
  grid->inside_num = grid->center_num = grid->filled_num = 0;
  grid->depth = zAlloc( float, grid->total );
  grid->count = zAlloc( int, grid->total );
  grid->shift = zAlloc( zVec3D, ZEO_PH3D_FILL_SHIFT_NUM );
  grid->face = zAlloc( int, zPH3DFaceNum(ph) );
  grid->ball = zAlloc( _zPH3DFillFaceBall, zPH3DFaceNum(ph) );
  if( !grid->depth || !grid->count || !grid->shift || !grid->face || !grid->ball ){
    ZALLOCERROR();
    _zPH3DFillGridDestroy( grid );
    return false;
  }
  _zPH3DFillGridInitShift( grid );
  for( i=0; i<grid->total; i++ ) grid->count[i] = -1;
  for( i=0; i<zPH3DFaceNum(ph); i++ ){
    grid->face[i] = i;
    zTri3DBarycenter( zPH3DFace(ph,i), &grid->ball[i].center );
    for( j=0; j<3; j++ )
      grid->ball[i].radius = zMax( grid->ball[i].radius, zVec3DDist( zPH3DFaceVert(ph,i,j), &grid->ball[i].center ) );
    grid->ball[i].radius *= 1 + 1.0e-12;
  }
  _zPH3DFillGridSetBlock( grid, begin, grid->size, zPH3DFaceNum(ph), 0 );
  return true;
}

/* count representative points covered by a candidate of a sphere. The numbers of points not covered yet
 * and that of spheres that cover the others are put into fresh and overlap, respectively. If update is the
 * true value, the sphere is added. */
static int _zPH3DFillGridCount(_zPH3DFillGrid *grid, const _zPH3DFillCandidate *cand, int *fresh, int *overlap, bool update)
{
  zVec3D d, *shift;
  double r, r2, w;
  int i, j, k, l, index, n = 0, min[3], max[3];

  r = cand->radius / grid->h;
  r2 = zSqr( cand->radius );
  /* cells farther than the radius plus half of the edge have no points in the sphere. */
  for( i=0; i<3; i++ ){
    l = zMin( r + 0.5, grid->size[i] );
    min[i] = zMax( cand->i[i] - l, 0 );
    max[i] = zMin( cand->i[i] + l, grid->size[i] - 1 );
  }
  *fresh = *overlap = 0;
  for( i=min[0]; i<=max[0]; i++ )
    for( j=min[1]; j<=max[1]; j++ ){
      w = r * r - zSqr( zMax( abs( i - cand->i[0] ) - 0.5, 0 ) ) - zSqr( zMax( abs( j - cand->i[1] ) - 0.5, 0 ) );
      if( w <= 0 ) continue;
      l = zMin( sqrt( w ) + 0.5, grid->size[2] );
      min[2] = zMax( cand->i[2] - l, 0 );
      max[2] = zMin( cand->i[2] + l, grid->size[2] - 1 );
      for( k=min[2]; k<=max[2]; k++ ){
        index = _zPH3DFillGridIndex( grid, i, j, k );
        if( grid->count[index] < 0 ) continue;
        shift = _zPH3DFillGridShift( grid, index );
        d.e[0] = shift->e[0] + grid->h * ( i - cand->i[0] );
        d.e[1] = shift->e[1] + grid->h * ( j - cand->i[1] );
        d.e[2] = shift->e[2] + grid->h * ( k - cand->i[2] );
        if( _zVec3DSqrNorm( &d ) >= r2 ) continue;
        n++;
        if( grid->count[index] == 0 )
          (*fresh)++;
        else
          *overlap += grid->count[index];
        if( update ) grid->count[index]++;
      }
    }
  return n;
}

/* gain of a candidate of a sphere, namely, the volume newly filled with it subtracted by the weighted
 * volumes overlapping with the others and sticking out of the polyhedron in the unit of the cell. */
static double _zPH3DFillGridGain(_zPH3DFillGrid *grid, const _zPH3DFillCandidate *cand, double weight)
{
  double out;
  int n, fresh, overlap;

  n = _zPH3DFillGridCount( grid, cand, &fresh, &overlap, false );
  out = 4.0 * zPI / 3.0 * pow( cand->radius / grid->h, 3 ) - n;
  return fresh - weight * overlap - ZEO_PH3D_FILL_WEIGHT_OUT * zMax( out, 0 );
}

/* reset gains of candidates of spheres to the upper limits of them, namely, the number of cells that can
 * have points in each sphere. */
static void _zPH3DFillGridResetGain(const _zPH3DFillGrid *grid, _zPH3DFillCandidate *cand, int num)
{
  int i;

  for( i=0; i<num; i++ )
    cand[i].gain = 4.0 * zPI / 3.0 * pow( cand[i].radius / grid->h + sqrt(3), 3 );
}

/* create candidates of spheres at all centers of cells inside of a polyhedron. */
static _zPH3DFillCandidate *_zPH3DFillGridCreateCandidate(const _zPH3DFillGrid *grid, double tol, int *num)
{
  _zPH3DFillCandidate *cand = NULL;
  double radius, radius_min;
  int i, j, k, pass;

  radius_min = grid->h; /* smaller spheres are not measurable */
  for( pass=0; pass<2; pass++ ){
    *num = 0;
    for( i=0; i<grid->size[0]; i++ )
      for( j=0; j<grid->size[1]; j++ )
        for( k=0; k<grid->size[2]; k++ ){
          if( ( radius = grid->depth[_zPH3DFillGridIndex(grid,i,j,k)] ) <= 0 ) continue;
          for( radius+=tol; radius>=radius_min; radius*=ZEO_PH3D_FILL_RADIUS_RATIO ){
            if( cand ){
              cand[*num].i[0] = i;
              cand[*num].i[1] = j;
              cand[*num].i[2] = k;
              cand[*num].radius = radius;
            }
            (*num)++;
          }
        }
    if( *num == 0 || cand ) break;
    if( !( cand = zAlloc( _zPH3DFillCandidate, *num ) ) ){
      ZALLOCERROR();
      break;
    }
  }
  return cand;
}

/* find the best candidate. Since the gain never increases unless the weight is changed, candidates with
 * the latest gains less than the best are skipped. */
static _zPH3DFillCandidate *_zPH3DFillGridBestCandidate(_zPH3DFillGrid *grid, _zPH3DFillCandidate *cand, int num, double weight)
{
  _zPH3DFillCandidate *best = NULL;
  double gain = 0;
  int i;

  for( i=0; i<num; i++ ){
    if( cand[i].gain <= gain ) continue;
    cand[i].gain = _zPH3DFillGridGain( grid, &cand[i], weight );
    if( cand[i].gain > gain ){
      gain = cand[i].gain;
      best = &cand[i];
    }
  }
  return best;
}

/* fill a grid with spheres one after another in the descending order of gain. */
static bool _zPH3DFillGridSphere(_zPH3DFillGrid *grid, double fillratio, double tol, zSphere3DList *list)
{
  _zPH3DFillCandidate *cand, *best;
  zSphere3D sphere;
  zVec3D center;
  double weight = ZEO_PH3D_FILL_WEIGHT_OVERLAP;
  int i, num, fresh, overlap;
  bool ret = true;

  if( !( cand = _zPH3DFillGridCreateCandidate( grid, tol, &num ) ) ) return num == 0;
  _zPH3DFillGridResetGain( grid, cand, num );
  while( grid->filled_num < fillratio * grid->inside_num && zListSize(list) < ZEO_FILL_SPHERE_NUM_MAX ){
    if( !( best = _zPH3DFillGridBestCandidate( grid, cand, num, weight ) ) ){
      if( weight == 0 ) break;
      /* allow more overlap to increase the filled volume. */
      if( ( weight *= 0.5 ) < ZEO_PH3D_FILL_WEIGHT_OVERLAP_MIN ) weight = 0;
      _zPH3DFillGridResetGain( grid, cand, num );
      continue;
    }
    _zPH3DFillGridCount( grid, best, &fresh, &overlap, true );
    grid->filled_num += fresh;
    for( i=0; i<3; i++ )
      center.e[i] = grid->org.e[i] + grid->h * best->i[i];
    zSphere3DCreate( &sphere, &center, best->radius, 0 );
    if( !zSphere3DListAdd( list, &sphere ) ){
      zSphere3DListDestroy( list );
      ret = false;
      break;
    }
  }
  free( cand );
  return ret;
}

/* fill a 3D polyhedron with spheres. */
int zPH3DFillSphere(const zPH3D *ph, double fillratio, double tol, zSphere3DList *list)
{
  _zPH3DFillGrid grid;
  zAABox3D box;
  double volume, length;

  zListInit( list );
  if( !( fillratio > 0 && fillratio <= 1 ) ){
    ZRUNERROR( ZEO_ERR_PH_INVALID_FILLRATIO, fillratio );
    return 0;
  }
  if( zPH3DFaceNum(ph) == 0 ){
    ZRUNERROR( ZEO_ERR_NOFACE );
    return 0;
  }
  zPH3DAABB( ph, &box );
  length = zMax3( box.max.c.x - box.min.c.x, box.max.c.y - box.min.c.y, box.max.c.z - box.min.c.z );
  volume = fabs( zPH3DVolume( ph ) );
  if( !( volume > zTOL * length * length * length ) ){
    ZRUNERROR( ZEO_ERR_PH_NOVOLUME );
    return 0;
  }
  if( !zPH3DIsClosed( ph ) ) ZRUNWARN( ZEO_WARN_PH_NOTCLOSED );
  if( !_zPH3DFillGridCreate( &grid, ph, &box, volume ) ) return 0;
  if( _zPH3DFillGridSphere( &grid, fillratio, 0.5 * length * zMax( tol, 0 ), list ) ){
    if( zListIsEmpty( list ) )
      ZRUNERROR( ZEO_ERR_PH_NOVOLUME );
    else
    if( grid.filled_num < fillratio * grid.inside_num )
      ZRUNWARN( ZEO_WARN_PH_FILLRATIO, zListSize(list), (double)grid.filled_num / grid.inside_num, fillratio );
  }
  _zPH3DFillGridDestroy( &grid );
  return zListSize(list);
}

/* volume of a 3D polyhedron.
 * It is measured from a vertex instead of the origin to avoid cancellation. */
double zPH3DVolume(const zPH3D *ph)
{
  int i;
  double v;

  for( v=0, i=0; i<zPH3DFaceNum(ph); i++ )
    v += zTri3DConeVolume( zPH3DFace(ph,i), zPH3DFaceVert(ph,0,0) );
  return v;
}

/* barycenter of a 3D polyhedron.
 * It is measured from a vertex instead of the origin to avoid cancellation. */
zVec3D *zPH3DBarycenter(const zPH3D *ph, zVec3D *c)
{
  int i, j;
  zVec3D *ref, d;
  double v, vol;

  zVec3DZero( c );
  if( zPH3DFaceNum(ph) <= 0 ) return c;
  ref = zPH3DFaceVert(ph,0,0);
  for( vol=0, i=0; i<zPH3DFaceNum(ph); i++ ){
    v = zTri3DConeVolume( zPH3DFace(ph,i), ref );
    vol += v;
    for( j=0; j<3; j++ ){
      _zVec3DSub( zPH3DFaceVert(ph,i,j), ref, &d );
      _zVec3DCatDRC( c, 0.25*v, &d );
    }
  }
  if( vol > 0 )
    zVec3DDivDRC( c, vol );
  return zVec3DAddDRC( c, ref );
}

/* inertia tensor about barycenter of a 3D polyhedron.
 * It is the sum of those of cones with the common apex at the barycenter to avoid cancellation. */
zMat3D *zPH3DBaryInertia(const zPH3D *ph, double density, zMat3D *inertia)
{
  int i, j;
  zVec3D c, v[3];
  zTri3D tri;
  zMat3D ic;

  zPH3DBarycenter( ph, &c );
  zMat3DZero( inertia );
  for( i=0; i<zPH3DFaceNum(ph); i++ ){
    for( j=0; j<3; j++ ){
      _zVec3DSub( zPH3DFaceVert(ph,i,j), &c, &v[j] );
      zTri3DSetVert( &tri, j, &v[j] );
    }
    zTri3DConeInertia( &tri, density, &ic );
    _zMat3DAddDRC( inertia, &ic );
  }
  return inertia;
}

/* inertia tensor about barycenter of a 3D polyhedron from mass. */
zMat3D *zPH3DBaryInertiaMass(const zPH3D *ph, double mass, zMat3D *inertia)
{
  return zPH3DBaryInertia( ph, mass / zPH3DVolume( ph ), inertia );
}

/* inertia tensor of a 3D polyhedron.
 * It is converted from that about the barycenter based on the parallel axis theorem. */
zMat3D *zPH3DInertia(const zPH3D *ph, double density, zMat3D *inertia)
{
  zVec3D c;

  zPH3DBarycenter( ph, &c );
  zPH3DBaryInertia( ph, density, inertia );
  _zMat3DCatVec3DDoubleOuterProdDRC( inertia, -density * zPH3DVolume( ph ), &c );
  return inertia;
}

/* inertia tensor of a 3D polyhedron from mass. */
zMat3D *zPH3DInertiaMass(const zPH3D *ph, double mass, zMat3D *inertia)
{
  return zPH3DInertia( ph, mass / zPH3DVolume( ph ), inertia );
}

/* axis-aligned bounding box of a 3D polyhedron. */
zAABox3D *zPH3DAABB(const zPH3D *ph, zAABox3D *aabb)
{
  int i;

  if( zPH3DVertNum(ph) <= 0 ){
    zAABox3DInit( aabb );
    return NULL;
  }
  zVec3DCopy( zPH3DVert(ph,0), &aabb->min );
  zVec3DCopy( zPH3DVert(ph,0), &aabb->max );
  for( i=1; i<zPH3DVertNum(ph); i++ )
    zAABox3DEnlarge( aabb, zPH3DVert(ph,i) );
  return aabb;
}

/* comparison of edges given by pairs of vertex indices and directions. */
static int _zPH3DEdgeCmp(const void *e1, const void *e2)
{
  const int *a = (const int *)e1, *b = (const int *)e2;

  if( a[0] != b[0] ) return a[0] < b[0] ? -1 : 1;
  return a[1] < b[1] ? -1 : a[1] > b[1] ? 1 : 0;
}

/* check if a 3D polyhedron is closed. */
bool zPH3DIsClosed(const zPH3D *ph)
{
  int *edge, n, i, j, k, u, v, sum;
  bool ret = false;

  if( zPH3DFaceNum(ph) <= 0 ) return false;
  n = 3 * zPH3DFaceNum(ph);
  if( !( edge = zAlloc( int, 3*n ) ) ){
    ZALLOCERROR();
    return false;
  }
  for( i=0; i<zPH3DFaceNum(ph); i++ )
    for( j=0; j<3; j++ ){
      u = zPH3DFaceVert(ph,i,j) - zPH3DVertBuf(ph);
      v = zPH3DFaceVert(ph,i,(j+1)%3) - zPH3DVertBuf(ph);
      if( u == v ) goto TERMINATE; /* degenerate face */
      k = 9*i + 3*j;
      edge[k  ] = zMin( u, v );
      edge[k+1] = zMax( u, v );
      edge[k+2] = u < v ? 1 : -1; /* direction */
    }
  qsort( edge, n, sizeof(int)*3, _zPH3DEdgeCmp );
  /* the numbers of faces running along an edge in both directions are equal */
  for( i=0; i<n; i=j ){
    for( sum=0, j=i; j<n && _zPH3DEdgeCmp( &edge[3*i], &edge[3*j] ) == 0; j++ ) sum += edge[3*j+2];
    if( sum != 0 ) goto TERMINATE;
  }
  ret = true;
 TERMINATE:
  zFree( edge );
  return ret;
}

/* comparison of edges given by pairs of vertex indices, followed by a face and the opposite vertex. */
static int _zPH3DEdgeFaceCmp(const void *e1, const void *e2)
{
  const int *a = (const int *)e1, *b = (const int *)e2;

  if( a[0] != b[0] ) return a[0] < b[0] ? -1 : 1;
  return a[1] < b[1] ? -1 : a[1] > b[1] ? 1 : 0;
}

/* root of a face in the union-find forest. */
static int _zPH3DFaceRoot(int *parent, int i)
{
  int r, next;

  for( r=i; parent[r]!=r; r=parent[r] );
  while( parent[i] != r ){ /* path compression */
    next = parent[i];
    parent[i] = r;
    i = next;
  }
  return r;
}

/* depth of a concave edge from a vertex v0 to another v1 of a face. a is the vertex of the face
 * opposite to the edge, and b is that of the other face sharing the edge. The four vertices form a
 * tetrahedron, the signed volume of which is positive if the edge is concave. The depth is the minimum
 * height of the tetrahedron, namely, the ratio of the volume to the maximum area of its faces, which is
 * reliable even if the faces are so thin that their normal vectors are not. It is zero for a convex edge,
 * and if the volume is not larger than its rounding error, which is the case of almost collinear vertices. */
static double _zPH3DEdgeConcavity(const zVec3D *v0, const zVec3D *v1, const zVec3D *a, const zVec3D *b)
{
  zVec3D e, da, db, n;
  double v, s, smax;

  _zVec3DSub( v1, v0, &e );
  _zVec3DSub( a, v0, &da );
  _zVec3DSub( b, v0, &db );
  _zVec3DOuterProd( &e, &da, &n );
  v = _zVec3DInnerProd( &n, &db ) - 8 * DBL_EPSILON * _zVec3DNorm(&e) * _zVec3DNorm(&da) * _zVec3DNorm(&db);
  if( v <= 0 ) return 0;
  smax = _zVec3DNorm( &n );
  _zVec3DOuterProd( &e, &db, &n );
  if( ( s = _zVec3DNorm( &n ) ) > smax ) smax = s;
  _zVec3DOuterProd( &da, &db, &n );
  if( ( s = _zVec3DNorm( &n ) ) > smax ) smax = s;
  _zVec3DSubDRC( &da, &e );
  _zVec3DSubDRC( &db, &e );
  _zVec3DOuterProd( &da, &db, &n );
  if( ( s = _zVec3DNorm( &n ) ) > smax ) smax = s;
  return v / smax;
}

/* check if a face of a 3D polyhedron is supporting, namely, if no vertices are in front of the face
 * beyond a tolerance. */
static bool _zPH3DFaceIsSupporting(const zPH3D *ph, int i, double tol)
{
  int j;

  for( j=0; j<zPH3DVertNum(ph); j++ )
    if( _zPH3DEdgeConcavity( zPH3DFaceVert(ph,i,0), zPH3DFaceVert(ph,i,1),
          zPH3DFaceVert(ph,i,2), zPH3DVert(ph,j) ) > tol ) return false;
  return true;
}

/* check if a closed 3D polyhedron is convex.
 * Due to the theorem by Tietze, a connected closed surface without self-intersection is convex if
 * it is locally convex at every edge. A polyhedron that has an edge shared by more than two faces or
 * consists of more than one components is not convex. Since a concave edge might be hidden by
 * degenerate faces between two non-degenerate faces, it is also checked if the non-degenerate faces
 * adjacent to degenerate ones are supporting. */
bool zPH3DIsConvex(const zPH3D *ph)
{
  zAABox3D aabb;
  int *edge, *parent = NULL, *e, n, i, j, u, v, f, g, ncomp;
  bool *isdegenerate = NULL, *isadjacent = NULL, ret = false;
  double tol;

  if( zPH3DFaceNum(ph) <= 0 ) return false;
  zPH3DAABB( ph, &aabb );
  tol = zTOL * zMax3( aabb.max.c.x - aabb.min.c.x, aabb.max.c.y - aabb.min.c.y, aabb.max.c.z - aabb.min.c.z );
  n = 3 * zPH3DFaceNum(ph);
  if( !( edge = zAlloc( int, 5*n ) ) || !( parent = zAlloc( int, zPH3DFaceNum(ph) ) ) ||
      !( isdegenerate = zAlloc( bool, zPH3DFaceNum(ph) ) ) || !( isadjacent = zAlloc( bool, zPH3DFaceNum(ph) ) ) ){
    ZALLOCERROR();
    goto TERMINATE;
  }
  /* each record: the smaller and larger indices of vertices, face, the opposite vertex, and direction */
  for( e=edge, i=0; i<zPH3DFaceNum(ph); i++ ){
    parent[i] = i;
    isdegenerate[i] = zTri3DIsDegenerate( zPH3DFace(ph,i), tol );
    for( j=0; j<3; j++, e+=5 ){
      u = zPH3DFaceVert(ph,i,j) - zPH3DVertBuf(ph);
      v = zPH3DFaceVert(ph,i,(j+1)%3) - zPH3DVertBuf(ph);
      e[0] = zMin( u, v );
      e[1] = zMax( u, v );
      e[2] = i;
      e[3] = zPH3DFaceVert(ph,i,(j+2)%3) - zPH3DVertBuf(ph);
      e[4] = u < v ? 0 : 1;
    }
  }
  qsort( edge, n, sizeof(int)*5, _zPH3DEdgeFaceCmp );
  for( ncomp=zPH3DFaceNum(ph), e=edge, i=0; i<n; i+=2, e+=10 ){
    if( i+1 >= n || _zPH3DEdgeFaceCmp( e, e+5 ) != 0 ||
        ( i+2 < n && _zPH3DEdgeFaceCmp( e, e+10 ) == 0 ) )
      goto TERMINATE; /* an edge shared by more than two faces */
    if( _zPH3DEdgeConcavity( zPH3DVert(ph,e[e[4]]), zPH3DVert(ph,e[1-e[4]]),
          zPH3DVert(ph,e[3]), zPH3DVert(ph,e[8]) ) > tol ) goto TERMINATE;
    if( isdegenerate[e[2]] != isdegenerate[e[7]] ) isadjacent[isdegenerate[e[2]] ? e[7] : e[2]] = true;
    /* union of the two faces */
    if( ( f = _zPH3DFaceRoot( parent, e[2] ) ) != ( g = _zPH3DFaceRoot( parent, e[7] ) ) ){
      parent[f] = g;
      ncomp--;
    }
  }
  if( ncomp > 1 ) goto TERMINATE;
  for( i=0; i<zPH3DFaceNum(ph); i++ )
    if( isadjacent[i] && !_zPH3DFaceIsSupporting( ph, i, tol ) ) goto TERMINATE;
  /* the convexity is unknown if all faces are degenerate */
  for( i=0; i<zPH3DFaceNum(ph); i++ )
    if( !isdegenerate[i] ){
      ret = true;
      break;
    }
 TERMINATE:
  zFree( edge );
  zFree( parent );
  zFree( isdegenerate );
  zFree( isadjacent );
  return ret;
}

/* solid modeling */

/* next vertex of the bottom loop. */
static int _zPH3DLoopNext(int n, int i)
{
  if( ++i == n ) i = 0;
  return i;
}

/* triangulate the bottom loop. */
static int _zPH3DSweepBottom(zVec3DArray *va, zTri3D f[], const zVec3D *ref)
{
  zTri3DList tlist;
  int nf;

  nf = zVec3DArrayTriangulate( va, &tlist );
  zTri3DListAlign( &tlist, ref );
  zTri3DListCopyArray( &tlist, f, nf );
  zTri3DListDestroy( &tlist );
  return nf;
}

/* create a prism by extrusion from the bottom loop. */
zPH3D *zPH3DCreatePrism(zPH3D *prism, const zVec3D bottom[], int n, const zVec3D *shift)
{
  int i, i1, nf;
  zTri3D *(*_tri)(zTri3D*,const zVec3D*,const zVec3D*,const zVec3D*) = zTri3DCreate;
  zVec3D ref;
  zVec3DArray va;

  if( !zPH3DAlloc( prism, n*2, 4*(n-1) ) ) return NULL;
  /* vertices */
  for( i=0; i<n; i++ ){
    zVec3DCopy( &bottom[i], zPH3DVert(prism,i) );
    zVec3DAdd( &bottom[i], shift, zPH3DVert(prism,i+n) );
  }
  /* bottom faces */
  zVec3DRev( shift, &ref );
  zArrayAssign( &va, n, zPH3DVert(prism,0) );
  nf = _zPH3DSweepBottom( &va, zPH3DFace(prism,0), &ref );
  zVec3DRevDRC( &ref );
  zArrayAssign( &va, n, zPH3DVert(prism,n) );
  nf+= _zPH3DSweepBottom( &va, zPH3DFace(prism,nf), &ref );

  if( nf > 2*(n-2) ) goto ZPH3DPRISM_FATAL_ERROR;
  /* side faces */
  i = zPH3DFaceVert(prism,0,0) - zPH3DVertBuf(prism);
  i1 = _zPH3DLoopNext( n, i );
  if( zPH3DFaceVert(prism,0,1)-zPH3DVertBuf(prism) == i1 )
    _tri = zTri3DCreateFlip; /* direct faces outwards */
  else if( zPH3DFaceVert(prism,0,2)-zPH3DVertBuf(prism) != i1 )
    goto ZPH3DPRISM_FATAL_ERROR;
  for( i=0; i<n; i++, nf+=2 ){
    i1 = _zPH3DLoopNext(n,i);
    _tri( zPH3DFace(prism,nf),
      zPH3DVert(prism,i), zPH3DVert(prism,i1)  , zPH3DVert(prism,i1+n) );
    _tri( zPH3DFace(prism,nf+1),
      zPH3DVert(prism,i), zPH3DVert(prism,i1+n), zPH3DVert(prism,i+n) );
  }
  if( nf < 4*(n-1) ){
    zArrayResize( zPH3DFaceArray(prism), nf );
    zArrayRealloc( zPH3DFaceArray(prism), zTri3D, nf );
  }
  return prism;
 ZPH3DPRISM_FATAL_ERROR:
  ZRUNERROR( ZEO_ERR_FATAL );
  zPH3DDestroy( prism );
  return NULL;
}

/* create a pyramid from the bottom loop and a vertex. */
zPH3D *zPH3DCreatePyramid(zPH3D *pyr, const zVec3D bottom[], int n, const zVec3D *vert)
{
  int i, i1, nf;
  zTri3D *(*_tri)(zTri3D*,const zVec3D*,const zVec3D*,const zVec3D*) = zTri3DCreate;
  zVec3D ref;
  zVec3DArray va;

  if( !zPH3DAlloc( pyr, n+1, 2*(n-1) ) ) return NULL;
  /* vertices */
  for( i=0; i<n; i++ )
    zVec3DCopy( &bottom[i], zPH3DVert(pyr,i) );
  zVec3DCopy( vert, zPH3DVert(pyr,n) );
  /* bottom faces */
  zVec3DSub( zPH3DVert(pyr,0), vert, &ref );
  zArrayAssign( &va, n, zPH3DVert(pyr,0) );
  nf = _zPH3DSweepBottom( &va, zPH3DFace(pyr,0), &ref );

  if( nf > n-2 ) goto ZPH3DPYRAMID_FATAL_ERROR;
  /* side faces */
  i = zPH3DFaceVert(pyr,0,0) - zPH3DVertBuf(pyr);
  i1 = _zPH3DLoopNext( n, i );
  if( zPH3DFaceVert(pyr,0,1)-zPH3DVertBuf(pyr) == i1 )
    _tri = zTri3DCreateFlip; /* direct faces outwards */
  else if( zPH3DFaceVert(pyr,0,2)-zPH3DVertBuf(pyr) != i1 )
    goto ZPH3DPYRAMID_FATAL_ERROR;
  for( i=0; i<n; i++, nf++ )
    _tri( zPH3DFace(pyr,nf),
      zPH3DVert(pyr,i), zPH3DVert(pyr,_zPH3DLoopNext(n,i)), zPH3DVert(pyr,n) );
  if( nf < 2*(n-1) ){
    zArrayResize( zPH3DFaceArray(pyr), nf );
    zArrayRealloc( zPH3DFaceArray(pyr), zTri3D, nf );
  }

  return pyr;
 ZPH3DPYRAMID_FATAL_ERROR:
  ZRUNERROR( ZEO_ERR_FATAL );
  zPH3DDestroy( pyr );
  return NULL;
}

/* create a torus from a section loop. */
zPH3D *zPH3DCreateTorus(zPH3D *torus, const zVec3D loop[], int n, int div, const zVec3D *center, const zVec3D *axis)
{
  int i, i0, j, j0, k;
  zVec3D d, a, *v;

  if( !zPH3DAlloc( torus, n*div, 2*n*div ) ) return NULL;
  /* vertices */
  for( i=0; i<n; i++ ){
    zVec3DSub( &loop[i], center, &d );
    for( j=0; j<div; j++ ){
      zVec3DMul( axis, zPIx2 * j / div, &a );
      zVec3DRot( &d, &a, zPH3DVert( torus, ( k = i*div+j ) ) );
      zVec3DAddDRC( zPH3DVert(torus,k), center );
    }
  }
  /* faces, the normal vectors of which are computed from the vertices */
  for( i0=n-1, i=0; i<n; i0=i++ )
    for( j0=div-1, j=0; j<div; j0=j++ ){
      v = zPH3DVert( torus, i0*div+j0 );
      k = i*div + j;
      zTri3DCreate( zPH3DFace(torus,2*k  ),
        zPH3DVert(torus,k), zPH3DVert(torus,i0*div+j), v );
      zTri3DCreate( zPH3DFace(torus,2*k+1),
        zPH3DVert(torus,k), v, zPH3DVert(torus,i*div+j0) );
    }
  /* facet direction correction */
  if( zPH3DVolume(torus) < 0 )
    for( i=0; i<zPH3DFaceNum(torus); i++ )
      zTri3DFlipDRC( zPH3DFace(torus,i) );
  return torus;
}

/* create a solid revolution by lathe. */
zPH3D *zPH3DCreateLathe(zPH3D *lathe, const zVec3D rim[], int n, int div, const zVec3D *center, const zVec3D *axis)
{
  int i, i0, j, j0, k;
  zVec3D d, a, *v;

  if( !zPH3DAlloc( lathe, n*div, 2*(n-1)*div+2*(div-2) ) ) return NULL;
  /* vertices */
  for( i=0; i<n; i++ ){
    zVec3DSub( &rim[i], center, &d );
    for( j=0; j<div; j++ ){
      zVec3DMul( axis, zPIx2 * j / div, &a );
      zVec3DRot( &d, &a, zPH3DVert( lathe, ( k = i*div+j ) ) );
      zVec3DAddDRC( zPH3DVert(lathe,k), center );
    }
  }
  /* side faces */
  for( i0=0, i=1; i<n; i0=i++ )
    for( j0=div-1, j=0; j<div; j0=j++ ){
      v = zPH3DVert( lathe, i*div+j0 );
      k = i0*div + j;
      zTri3DCreate( zPH3DFace(lathe,2*k  ),
        zPH3DVert(lathe,k), zPH3DVert(lathe,i0*div+j0), v );
      zTri3DCreate( zPH3DFace(lathe,2*k+1),
        zPH3DVert(lathe,k), v, zPH3DVert(lathe,i*div+j) );
    }
  /* bottom faces */
  for( k=2*(n-1)*div, i0=div-2, j0=(n-1)*div ,j=2; j<div; k++, j++ ){
    zTri3DCreate( zPH3DFace(lathe,k),
      zPH3DVert(lathe,0), zPH3DVert(lathe,j-1), zPH3DVert(lathe,j) );
    zTri3DCreate( zPH3DFace(lathe,k+i0),
      zPH3DVert(lathe,j0), zPH3DVert(lathe,j0+j-1), zPH3DVert(lathe,j0+j) );
  }
  /* facet direction correction */
  if( zPH3DVolume(lathe) < 0 )
    for( i=0; i<zPH3DFaceNum(lathe); i++ )
      zTri3DFlipDRC( zPH3DFace(lathe,i) );
  return lathe;
}

/* flag to print status while reading polyhedral model from a file. */
bool zeo_ph_echo_while_reading = false;

/* parse ZTK format */

static void *_zPH3DVertFromZTK(void *obj, int i, void *arg, ZTK *ztk)
{
  int vi, n;
  zVec3D *v;

  if( ( vi = ZTKInt(ztk) ) != i )
    ZRUNWARN( ZEO_WARN_PH_VERT_UNMATCH, vi );
  if( zArraySize((zVec3DArray*)arg) > 0 ){
    n = zArraySize((zVec3DArray*)arg);
    v = zArrayElemNC((zVec3DArray*)arg,i);
  } else{
    n = zPH3DVertNum((zPH3D*)obj);
    v = zPH3DVert((zPH3D*)obj,i);
  }
  zVec3DFromZTK( v, ztk );
  if( zeo_ph_echo_while_reading ){
    i++;
    eprintf( "\r%d/%d vertices", i, n );
    if( i == n ) eprintf( "\n" );
  }
  return obj;
}

static void *_zPH3DFaceFromZTK(void *obj, int i, void *arg, ZTK *ztk)
{
  int i0, i1, i2;

  if( ( i0 = ZTKInt(ztk) ) >= zPH3DVertNum((zPH3D*)obj) ){
    ZRUNERROR( ZEO_ERR_PH_INVALID_VERT_ID, i0 );
    return NULL;
  }
  if( ( i1 = ZTKInt(ztk) ) >= zPH3DVertNum((zPH3D*)obj) ){
    ZRUNERROR( ZEO_ERR_PH_INVALID_VERT_ID, i1 );
    return NULL;
  }
  if( ( i2 = ZTKInt(ztk) ) >= zPH3DVertNum((zPH3D*)obj) ){
    ZRUNERROR( ZEO_ERR_PH_INVALID_VERT_ID, i2 );
    return NULL;
  }
  zTri3DCreate( zPH3DFace((zPH3D*)obj,i),
    zPH3DVert((zPH3D*)obj,i0), zPH3DVert((zPH3D*)obj,i1), zPH3DVert((zPH3D*)obj,i2) );
  if( zeo_ph_echo_while_reading ){
    i++;
    eprintf( "\r%d/%d facets", i, zPH3DFaceNum((zPH3D*)obj) );
    if( i == zPH3DFaceNum((zPH3D*)obj) ) eprintf( "\n" );
  }
  return obj;
}

static bool _zPH3DLoopArcFromZTK(ZTK *ztk, zVec2DList *vlist)
{
  zVec2D *v1, v2, d1, d2, c, d;
  zDir dir;
  double r, angle, cr;
  int div, n, i;

  dir = zDirFromStr( ZTKVal(ztk) );
  if( dir != ZEO_DIR_CW && dir != ZEO_DIR_CCW ){
    ZRUNERROR( ZEO_ERR_INVALID_DIR_NAME, ZTKVal(ztk) );
    return false;
  }
  ZTKValNext(ztk);
  r = ZTKDouble(ztk);
  if( ( n = div = ZTKInt(ztk) ) == 0 ){
    ZRUNERROR( ZEO_ERR_ZERODIV );
    return false;
  }
  if( ZTKValPtr(ztk) ){
    v2.e[0] = ZTKDouble(ztk);
    v2.e[1] = ZTKDouble(ztk);
  } else{
    zVec2DCopy( &zListTail(vlist)->data, &v2 );
    n--;
  }
  v1 = &zListHead(vlist)->data;
  /* center */
  zVec2DSub( &v2, v1, &d1 );
  zVec2DRot( &d1, dir == ZEO_DIR_CW ? -zPI_2 : zPI_2, &c );
  if( ( cr = zSqr(r) / zVec2DSqrNorm(&d1) - 0.25 ) < 0 ){
    ZRUNERROR( ZEO_ERR_PH_TOOSMALL_ARC, r );
    return false;
  }
  zVec2DMulDRC( &c, sqrt( cr ) );
  zVec2DCatDRC( &c, 0.5, &d1 );
  zVec2DAddDRC( &c, v1 );
  /* radius vector */
  zVec2DSub( v1, &c, &d1 );
  zVec2DSub( &v2, &c, &d2 );
  angle = zVec2DAngle( &d1, &d2 );
  /* vertices list */
  for( i=1; i<=n; i++ ){
    zVec2DRot( &d1, angle * i / div, &d );
    zVec2DAddDRC( &d, &c );
    if( !zVec2DListAdd( vlist, &d ) ) return false;
  }
  return true;
}
static void *_zPH3DLoopFromZTK(void *obj, int i, void *arg, ZTK *ztk)
{
  zAxis plane_axis, vert1_axis, vert2_axis;
  double plane_val;
  zVec2DList vlist;
  zVec2DListCell *cp;
  zVec2D v;
  int j;

  plane_axis = zAxisFromStr( ZTKVal(ztk) );
  if( plane_axis != zX && plane_axis != zY && plane_axis != zZ ){
    ZRUNERROR( ZEO_ERR_INVALID_AXIS_NAME, ZTKVal(ztk) );
    return NULL;
  }
  if( !ZTKValNext( ztk ) ){
    ZRUNERROR( ZEO_ERR_PH_INVALID_LOOP );
    return NULL;
  }
  plane_val = ZTKDouble(ztk);
  vert1_axis = ( plane_axis + 1 ) % 3;
  vert2_axis = ( plane_axis + 2 ) % 3;
  /* loop */
  zListInit( &vlist );
  while( ZTKValPtr(ztk) ){
    if( ZTKValCmp( ztk, "arc" ) ){
      ZTKValNext( ztk );
      if( !_zPH3DLoopArcFromZTK( ztk, &vlist ) ) break;
    } else{
      v.e[0] = ZTKDouble(ztk);
      v.e[1] = ZTKDouble(ztk);
      if( !zVec2DListAdd( &vlist, &v ) ) break;
    }
  }
  /* vertices */
  zArrayAlloc( (zVec3DArray*)arg, zVec3D, zListSize(&vlist) );
  if( zArraySize((zVec3DArray*)arg) != zListSize(&vlist) ) return NULL;
  j = 0;
  zListForEach( &vlist, cp ){
    ((zVec3D*)zArrayElemNC((zVec3DArray*)arg,j))->e[vert1_axis] = cp->data.e[0];
    ((zVec3D*)zArrayElemNC((zVec3DArray*)arg,j))->e[vert2_axis] = cp->data.e[1];
    ((zVec3D*)zArrayElemNC((zVec3DArray*)arg,j))->e[plane_axis] = plane_val;
    j++;
  }
  zVec2DListDestroy( &vlist );
  zeo_ph_echo_while_reading ? eprintf( "created a loop with %d vertices\n", zArraySize((zVec3DArray*)arg) ) : 0;
  return obj;
}

static void *_zPH3DCreatePrismFromZTK(void *obj, int i, void *arg, ZTK *ztk)
{
  zVec3D shift;

  if( zPH3DVertNum((zPH3D*)obj) > 0 || zPH3DFaceNum((zPH3D*)obj) > 0 ){
    ZRUNWARN( ZEO_WARN_PH_DUPDEF );
  } else{
    zVec3DFromZTK( &shift, ztk );
    obj = zPH3DCreatePrism( (zPH3D*)obj, zArrayBuf((zVec3DArray*)arg), zArraySize((zVec3DArray*)arg), &shift );
    zeo_ph_echo_while_reading ? eprintf( "created a prism\n" ) : 0;
    zArrayFree( (zVec3DArray*)arg );
  }
  return obj;
}

static void *_zPH3DCreatePyramidFromZTK(void *obj, int i, void *arg, ZTK *ztk)
{
  zVec3D shift;

  if( zPH3DVertNum((zPH3D*)obj) > 0 || zPH3DFaceNum((zPH3D*)obj) > 0 ){
    ZRUNWARN( ZEO_WARN_PH_DUPDEF );
  } else{
    zVec3DFromZTK( &shift, ztk );
    obj = zPH3DCreatePyramid( (zPH3D*)obj, zArrayBuf((zVec3DArray*)arg), zArraySize((zVec3DArray*)arg), &shift );
    zArrayFree( (zVec3DArray*)arg );
    zeo_ph_echo_while_reading ? eprintf( "created a pyramid\n" ) : 0;
  }
  return obj;
}

static const ZTKPrp __ztk_prp_ph[] = {
  { ZTK_KEY_ZEO_PH_VERT,   -1, _zPH3DVertFromZTK,    NULL },
  { ZTK_KEY_ZEO_PH_FACE,   -1, _zPH3DFaceFromZTK,    NULL },
  { ZTK_KEY_ZEO_PH_LOOP,    1, _zPH3DLoopFromZTK,    NULL },
  { ZTK_KEY_ZEO_PH_PRISM,   1, _zPH3DCreatePrismFromZTK,   NULL },
  { ZTK_KEY_ZEO_PH_PYRAMID, 1, _zPH3DCreatePyramidFromZTK, NULL },
};

/* read a 3D polyhedron from a ZTK format processor. */
zPH3D *zPH3DFromZTK(zPH3D *ph, ZTK *ztk)
{
  int num_vert, num_face;
  zVec3DArray varray;

  zPH3DInit( ph );
  zArrayInit( &varray );
  if( !ZTKKeyRewind( ztk ) ) return NULL;
  num_vert = ZTKCountKey( ztk, ZTK_KEY_ZEO_PH_VERT );
  num_face = ZTKCountKey( ztk, ZTK_KEY_ZEO_PH_FACE );
  if( ZTKCountKey( ztk, ZTK_KEY_ZEO_PH_PRISM ) > 0 ||
      ZTKCountKey( ztk, ZTK_KEY_ZEO_PH_PYRAMID ) > 0 ){
    if( num_face > 0 ){
      ZRUNERROR( ZEO_ERR_PH_INVALID_FACE, num_face );
      return NULL;
    }
    if( num_vert > 0 ){
      zArrayAlloc( &varray, zVec3D, num_vert );
      if( zArraySize(&varray) != num_vert ) return NULL;
    }
  } else{
    if( !zPH3DAllocVert( ph, num_vert ) || !zPH3DAllocFace( ph, num_face ) ) return NULL;
  }
  /* vertices & faces */
  ph = (zPH3D *)_ZTKEvalKey( ph, &varray, ztk, __ztk_prp_ph );
  if( zArraySize(&varray) != 0 )
    zArrayFree( &varray );
  return ph;
}

/* print a 3D polyhedron to a file. */
void zPH3DFPrintZTK(FILE *fp, const zPH3D *ph)
{
  int i;

  if( !ph || zPH3DVertNum(ph) == 0 ) return;
  for( i=0; i<zPH3DVertNum(ph); i++ ){
    fprintf( fp, "%s: %d ", ZTK_KEY_ZEO_PH_VERT, i );
    zVec3DFPrint( fp, zPH3DVert(ph,i) );
  }
  for( i=0; i<zPH3DFaceNum(ph); i++ ){
    fprintf( fp, "%s: %d %d %d\n", ZTK_KEY_ZEO_PH_FACE,
      (int)( zPH3DFaceVert(ph,i,0)-zPH3DVertBuf(ph) ),
      (int)( zPH3DFaceVert(ph,i,1)-zPH3DVertBuf(ph) ),
      (int)( zPH3DFaceVert(ph,i,2)-zPH3DVertBuf(ph) ) );
  }
}
