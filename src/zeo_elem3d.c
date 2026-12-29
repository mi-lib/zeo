/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_elem3d - 3D shape elements.
 */

#include <zeo/zeo_elem3d.h>
#include <zeo/zeo_mat2d.h>

/* ********************************************************** */
/* 3D line class.
 * ********************************************************** */

/* initialize a 3D line. */
ZEO_ELEM_LINEXD_INIT( 3D )

/* create a 3D line from a point and a direction vector. */
ZEO_ELEM_LINEXD_CREATE( 3D )

/* create a 3D line from two passing points. */
ZEO_ELEM_LINEXD_CREATE_TWOPOINT( 3D )

/* a 3D point on a line. */
ZEO_ELEM_LINEXD_POINT( 3D )

/* projection of a 3D point onto a line. */
ZEO_ELEM_LINEXD_PROJ_POINT( 3D )

/* distance from a 3D point to a line. */
ZEO_ELEM_LINEXD_DIST_FROM_POINT( 3D )

/* check if a 3D point is on a line. */
ZEO_ELEM_LINEXD_POINT_IS_ON( 3D )

/* find two end points of the common perpendicular of two 3D lines. */
void zLine3DCommonPerpEnd(const zLine3D *line1, const zLine3D *line2, zVec3D *p1, zVec3D *p2)
{
  zVec3D n, dp, v;
  double nn;

  /* n = d1 x d2, where |n| = |d1||d2|sin(theta) for the angle theta between the two lines. The
   * cross products avoid the cancellation in |d1|^2|d2|^2-(d1.d2)^2 for nearly parallel lines. */
  _zVec3DOuterProd( zLine3DDir(line1), zLine3DDir(line2), &n );
  nn = _zVec3DSqrNorm( &n );
  if( !( nn > zTOL * zTOL * _zVec3DSqrNorm(zLine3DDir(line1)) * _zVec3DSqrNorm(zLine3DDir(line2)) ) ){ /* parallel case */
    ZRUNWARN( ZEO_WARN_LINE3D_NOT_UNIQUE_COMMONPERP );
    zVec3DCopy( zLine3DOrg(line1), p1 );
    zLine3DProjPoint( line2, p1, p2 );
  } else{
    /* p1 = o1 + t1 d1 and p2 = o2 + t2 d2, where p2 - p1 is parallel to n, are satisfied by
     * t1 = ((o2-o1) x d2).n / |n|^2 and t2 = ((o2-o1) x d1).n / |n|^2. */
    _zVec3DSub( zLine3DOrg(line2), zLine3DOrg(line1), &dp );
    _zVec3DOuterProd( &dp, zLine3DDir(line2), &v );
    zLine3DPoint( line1, _zVec3DInnerProd( &v, &n ) / nn, p1 );
    _zVec3DOuterProd( &dp, zLine3DDir(line1), &v );
    zLine3DPoint( line2, _zVec3DInnerProd( &v, &n ) / nn, p2 );
  }
}

/* create the common perpendicular of two 3D lines. */
zLine3D *zLine3DCommonPerp(const zLine3D *line1, const zLine3D *line2, zVec3D *origin, zLine3D *commonperp)
{
  zVec3D p2;

  zLine3DCommonPerpEnd( line1, line2, origin, &p2 );
  return zLine3DCreateTwoPoints( commonperp, origin, &p2 );
}

/* distance between two 3D lines. */
double zDistLine3DLine3D(const zLine3D *line1, const zLine3D *line2)
{
  zVec3D p1, p2;

  zLine3DCommonPerpEnd( line1, line2, &p1, &p2 );
  return zVec3DDist( &p1, &p2 );
}

/* ********************************************************** */
/* 3D edge class
 * ********************************************************** */

/* initialize a 3D edge. */
ZEO_ELEM_EDGEXD_INIT( 3D )

/* create a 3D edge. */
ZEO_ELEM_EDGEXD_CREATE( 3D )

/* path vector of a 3D edge. */
ZEO_ELEM_EDGEXD_CALC_VEC( 3D )

/* distance between a point and a 3D edge. */
ZEO_ELEM_EDGEXD_DIST_FROM_POINT( 3D )

/* check if a point is on the edge (to be debugged). */
ZEO_ELEM_EDGEXD_POINT_IS_ON( 3D )

/* the closest point from the origin to a 3D edge, and find coefficents of linear sum. */
ZEO_ELEM_EDGEXD_CLOSEST_FROM_ORIGIN( 3D )

/* the closest point from point to a 3D edge. */
ZEO_ELEM_EDGEXD_CLOSEST( 3D )

/* contiguous vertix of a 3D edge to a point. */
ZEO_ELEM_EDGEXD_CONTIG_VERT( 3D )

/* print information of a 3D edge to a file. */
ZEO_ELEM_EDGEXD_FPRINT( 3D )

/* ********************************************************** */
/* 3D plane class
 * ********************************************************** */

/* create a plane. */
zPlane3D* zPlane3DCreate(zPlane3D *plane, const zVec3D *origin, const zVec3D *norm)
{
  if( zPlane3DSetNorm( plane, norm ) == 0 ){
    ZRUNERROR( ZEO_ERR_ELEM_DEG_PLANE );
    return NULL;
  }
  zPlane3DSetOrg( plane, (zVec3D*)origin );
  return plane;
}

/* signed distance between a point and a plane. */
double zPlane3DDistFromPoint(const zPlane3D *plane, const zVec3D *point)
{
  zVec3D tmp;

  zVec3DSub( point, zPlane3DOrg(plane), &tmp );
  return zVec3DInnerProd( &tmp, zPlane3DNorm(plane) );
}

/* check if a 3D point is on a 3D plane. */
bool zPlane3DPointIsOn(const zPlane3D *plane, const zVec3D *point, double margin)
{
  return zIsTol( zPlane3DDistFromPoint( plane, point ), margin );
}

/* project a 3D point onto a 3D plane. */
double zPlane3DProjPoint(const zPlane3D *plane, const zVec3D *p, zVec3D *projection)
{
  double d;

  d = zPlane3DDistFromPoint( plane, p );
  zVec3DCat( p, -d, zPlane3DNorm(plane), projection );
  return d;
}

/* print information of a plane to a file. */
void zPlane3DFPrint(FILE *fp, const zPlane3D *plane)
{
  fprintf( fp, "origin: " );
  zVec3DFPrint( fp, zPlane3DOrg(plane) );
  fprintf( fp, "norm: " );
  zVec3DFPrint( fp, zPlane3DNorm(plane) );
}

/* ********************************************************** */
/* 3D triangle class
 * ********************************************************** */

/* initialize a 3D triangle. */
zTri3D *zTri3DInit(zTri3D *tri)
{
  zTri3DSetVert( tri, 0, NULL );
  zTri3DSetVert( tri, 1, NULL );
  zTri3DSetVert( tri, 2, NULL );
  zTri3DSetNorm( tri, ZVEC3DZERO );
  return tri;
}

/* create a 3D triangle. */
zTri3D *zTri3DCreate(zTri3D *tri, const zVec3D *v1, const zVec3D *v2, const zVec3D *v3)
{
  zTri3DSetVert( tri, 0, (zVec3D*)v1 );
  zTri3DSetVert( tri, 1, (zVec3D*)v2 );
  zTri3DSetVert( tri, 2, (zVec3D*)v3 );
  if( v1 && v2 && v3 )
    if( !zTri3DCalcNorm(tri) ) return NULL;
  return tri;
}

/* create a 3D triangle in the flipped order. */
zTri3D *zTri3DCreateFlip(zTri3D *tri, const zVec3D *v1, const zVec3D *v2, const zVec3D *v3)
{
  return zTri3DCreate( tri, v1, v3, v2 );
}

/* flip a 3D triangle. */
zTri3D *zTri3DFlip(const zTri3D *src, zTri3D *dest)
{
  return zTri3DCreate( dest, zTri3DVert(src,0), zTri3DVert(src,2), zTri3DVert(src,1) );
}

/* copy a 3D triangle. */
zTri3D *zTri3DCopy(const zTri3D *src, zTri3D *dest)
{
  _zTri3DCopy( src, dest );
  return dest;
}

/* outer product of two edges of a 3D triangle. */
static zVec3D *_zTri3DOuterProd(const zTri3D *tri, zVec3D *n)
{
  zVec3D edge1, edge2;

  zVec3DSub( zTri3DVert(tri,1), zTri3DVert(tri,0), &edge1 );
  zVec3DSub( zTri3DVert(tri,2), zTri3DVert(tri,1), &edge2 );
  return zVec3DOuterProd( &edge1, &edge2, n );
}

/* area of a 3D triangle. */
double zTri3DArea(const zTri3D *tri)
{
  zVec3D norm;

  _zTri3DOuterProd( tri, &norm );
  return 0.5 * zVec3DNorm( &norm );
}

/* normal vector of a 3D triangle. */
zVec3D *zTri3DCalcNorm(zTri3D *tri)
{
  zVec3D edge[3];
  double l, l2max = 0;
  int i;

  for( i=0; i<3; i++ ){
    _zVec3DSub( zTri3DVertNext(tri,i), zTri3DVert(tri,i), &edge[i] );
    if( ( l = _zVec3DSqrNorm( &edge[i] ) ) > l2max ) l2max = l;
  }
  _zVec3DOuterProd( &edge[0], &edge[1], zTri3DNorm(tri) );
  /* The norm of the outer product, namely, twice the area of the triangle, is compared with the
   * squared length of the longest edge. The ratio is that of the minimum height of the triangle to
   * the longest edge, so that degenerate triangles are detected regardless of the size. Coincident
   * vertices and an overflow also result in the rejection. */
  l = _zVec3DNorm( zTri3DNorm(tri) );
  if( !( l > zTOL * l2max ) ){
    _zVec3DZero( zTri3DNorm(tri) );
    return NULL;
  }
  _zVec3DDivDRC( zTri3DNorm(tri), l );
  return zTri3DNorm(tri);
}

/* check if a 3D triangle is degenerate. */
bool zTri3DIsDegenerate(const zTri3D *tri, double tol)
{
  zVec3D edge[3], n;
  double l, lmax = 0;
  int i;

  for( i=0; i<3; i++ ){
    _zVec3DSub( zTri3DVertNext(tri,i), zTri3DVert(tri,i), &edge[i] );
    if( ( l = _zVec3DNorm( &edge[i] ) ) > lmax ) lmax = l;
  }
  /* the norm of the outer product, namely, twice the area, is the product of the longest edge and
   * the minimum height. */
  _zVec3DOuterProd( &edge[0], &edge[1], &n );
  return _zVec3DNorm( &n ) <= tol * lmax;
}

/* barycenter of a 3D triangle. */
ZEO_ELEM_TRIXD_BARYCENTER( 3D )

#define _zTri3DWeightedCenter(tri,w1,w2,w3,p) do{\
  double __d;\
  __d = (w1) + (w2) + (w3);\
  (p)->c.x = ( (w1)*zTri3DVert(tri,0)->c.x + (w2)*zTri3DVert(tri,1)->c.x + (w3)*zTri3DVert(tri,2)->c.x ) / __d;\
  (p)->c.y = ( (w1)*zTri3DVert(tri,0)->c.y + (w2)*zTri3DVert(tri,1)->c.y + (w3)*zTri3DVert(tri,2)->c.y ) / __d;\
  (p)->c.z = ( (w1)*zTri3DVert(tri,0)->c.z + (w2)*zTri3DVert(tri,1)->c.z + (w3)*zTri3DVert(tri,2)->c.z ) / __d;\
} while(0)

/* circumcenter of a 3D triangle relative to the vertex of the largest angle, namely, the vertex opposite
 * to the longest edge. Let A be the vertex, and u = B - A and w = C - A the edge vectors from A. The
 * circumcenter O is computed only from the edge vectors as
 *   O - A = ( |u|^2 w - |w|^2 u ) x ( u x w ) / ( 2 |u x w|^2 ),
 * which is accurate even for a thin triangle and is invariant to the translation of the triangle.
 * The index of A is returned. If the triangle is degenerate, -1 is returned. */
static int _zTri3DCircumcenterRel(const zTri3D *tri, zVec3D *u, zVec3D *w, zVec3D *oa)
{
  zVec3D n, y;
  double r[3], nn;
  int a;

  /* squared lengths of the edges opposite to the vertices */
  r[0] = zVec3DSqrDist( zTri3DVert(tri,1), zTri3DVert(tri,2) );
  r[1] = zVec3DSqrDist( zTri3DVert(tri,2), zTri3DVert(tri,0) );
  r[2] = zVec3DSqrDist( zTri3DVert(tri,0), zTri3DVert(tri,1) );
  a = r[0] >= r[1] ? ( r[0] >= r[2] ? 0 : 2 ) : ( r[1] >= r[2] ? 1 : 2 );
  _zVec3DSub( zTri3DVert(tri,(a+1)%3), zTri3DVert(tri,a), u );
  _zVec3DSub( zTri3DVert(tri,(a+2)%3), zTri3DVert(tri,a), w );
  _zVec3DOuterProd( u, w, &n );
  /* the same criterion with zTri3DCalcNorm(), namely, the norm of the outer product is compared with
   * the squared length of the longest edge. */
  if( !( ( nn = _zVec3DSqrNorm( &n ) ) > zTOL * zTOL * r[a] * r[a] ) ) return -1;
  _zVec3DMul( w, r[(a+2)%3], &y );
  _zVec3DCatDRC( &y, -r[(a+1)%3], u );
  _zVec3DOuterProd( &y, &n, oa );
  _zVec3DMulDRC( oa, 0.5 / nn );
  return a;
}

/* circumcenter of a 3D triangle */
ZEO_ELEM_TRIXD_CIRCUMCENTER( 3D )

/* incenter of a 3D triangle */
ZEO_ELEM_TRIXD_INCENTER( 3D )

/* orthocenter of a 3D triangle */
ZEO_ELEM_TRIXD_ORTHOCENTER( 3D )

/* contiguous vertix of a 3D triangle to a 3D point. */
ZEO_ELEM_TRIXD_CONTIG_VERT( 3D )

/* signed distance from a 3D point to the identical plane of a 3D triangle. */
double zTri3DDistFromPointToPlane(const zTri3D *tri, const zVec3D *point)
{
  zVec3D tmp;
  double d[3];
  int i;

  for( i=0; i<3; i++ ){
    zVec3DSub( point, zTri3DVert(tri,i), &tmp );
    d[i] = zVec3DInnerProd( &tmp, zTri3DNorm(tri) );
  }
  return ( d[0] + d[1] + d[2] ) / 3;
}

/* project a 3D point to a 3D triangle. */
double zTri3DProjPoint(const zTri3D *tri, const zVec3D *point, zVec3D *projection)
{
  double d;

  d = zTri3DDistFromPointToPlane( tri, point );
  zVec3DCat( point, -d, zTri3DNorm(tri), projection );
  return d;
}

/* check if a 3D point is on the identical plane of a 3D triangle. */
bool zTri3DPointIsOnPlane(const zTri3D *tri, const zVec3D *point, double margin)
{
  zVec3D tmp;

  zVec3DSub( point, zTri3DVert(tri,0), &tmp );
  if( zVec3DIsTiny( &tmp ) ) return true;
  /* ARGUMENT: Is this normalization necessary? */
  zVec3DNormalizeDRC( &tmp, 0 );
  return zIsTol( zVec3DInnerProd( &tmp, zTri3DNorm(tri) ), margin );
}

/* check if the projection of a 3D point to a 3D triangle is inside of the triangle (without margin). */
static bool _zTri3DProjIsInside(const zTri3D *tri, const zVec3D *point, zVec3D *projection)
{
  int i;
  zVec3D edge, n, d;

  zTri3DProjPoint( tri, point, projection );
  for( i=0; i<3; i++ ){
    zVec3DSub( zTri3DVertNext(tri,i), zTri3DVert(tri,i), &edge );
    zVec3DOuterProd( &edge, zTri3DNorm(tri), &n );
    zVec3DNormalizeDRC( &n, 0 );
    zVec3DSub( projection, zTri3DVert(tri,i), &d );
    if( zVec3DInnerProd( &n, &d ) > 0 ) return false;
  }
  return true;
}

/* test if the closest point on a triangle composed by three given 3D points to the origin is on an edge. */
static bool _zTri3DClosestFromOrigin_TestEdge(const zVec3D *vert0, const zVec3D *vert1, double *s0, double *s1, double *s2, zVec3D *closestpoint, double *dist_min)
{
  double dist;
  zVec3D cp;
  if( ( dist = zEdge3DClosestFromOrigin( vert0, vert1, s0, s1, &cp ) ) < *dist_min ){
    *s2 = 0;
    *dist_min = dist;
    zVec3DCopy( &cp, closestpoint );
    return true;
  }
  return false;
}

/* closest point on a 3D triangle to a 3D point.
 * the normal vector of the original triangle is used for the projection, since that of the triangle
 * translated by the point would be perturbed by the rounding error of the translation, which is
 * amplified for a thin triangle. */
static double _zTri3DClosest(const zTri3D *tri, const zVec3D *point, double *s0, double *s1, double *s2, zVec3D *closestpoint)
{
  zVec3D v[3], s;
  double inv_det, dist_min = HUGE_VAL;
  int i;

  if( !zVec3DIsTiny( zTri3DNorm(tri) ) && /* the normal vector of a degenerate triangle is zero */
      _zTri3DProjIsInside( tri, point, closestpoint ) ){
    for( i=0; i<3; i++ )
      zVec3DSub( zTri3DVert(tri,i), closestpoint, &v[i] );
    *s0 = zVec3DGrassmannProd( zTri3DNorm(tri), &v[1], &v[2] );
    *s1 = zVec3DGrassmannProd( zTri3DNorm(tri), &v[2], &v[0] );
    *s2 = zVec3DGrassmannProd( zTri3DNorm(tri), &v[0], &v[1] );
    inv_det = 1.0 / ( *s0 + *s1 + *s2 );
    *s0 *= inv_det;
    *s1 *= inv_det;
    *s2 *= inv_det;
    return zVec3DDist( point, closestpoint );
  }
  for( i=0; i<3; i++ )
    zVec3DSub( zTri3DVert(tri,i), point, &v[i] );
  for( i=0; i<3; i++ )
    if( _zTri3DClosestFromOrigin_TestEdge( &v[i], &v[(i+1)%3], &s.e[i], &s.e[(i+1)%3], &s.e[(i+2)%3], closestpoint, &dist_min ) ){
      *s0 = s.e[0]; *s1 = s.e[1]; *s2 = s.e[2];
    }
  zVec3DAddDRC( closestpoint, point );
  return dist_min;
}

/* closest point on a triangle composed by three given 3D points to the origin. */
double zTri3DClosestFromOrigin(const zVec3D *vert0, const zVec3D *vert1, const zVec3D *vert2, double *s0, double *s1, double *s2, zVec3D *closestpoint)
{
  zTri3D tri;

  zTri3DCreate( &tri, vert0, vert1, vert2 ); /* the normal vector is zero if degenerate */
  return _zTri3DClosest( &tri, ZVEC3DZERO, s0, s1, s2, closestpoint );
}

/* closest point to a 3D triangle. */
double zTri3DClosest(const zTri3D *tri, const zVec3D *point, zVec3D *closestpoint)
{
  double s[3];
  return _zTri3DClosest( tri, point, &s[0], &s[1], &s[2], closestpoint );
}

/* signed closest point to a 3D triangle. */
double zTri3DSignedClosest(const zTri3D *tri, const zVec3D *point, zVec3D *closestpoint)
{
  double dist;

  dist = zTri3DClosest( tri, point, closestpoint );
  return zTri3DDistFromPointToPlane( tri, point ) >= 0 ? dist : -dist;
}

/* signed distance from a 3D point to a 3D triangle. */
double zTri3DSignedDistFromPoint(const zTri3D *tri, const zVec3D *point)
{
  zVec3D cp;
  return zTri3DSignedClosest( tri, point, &cp );
}

/* distance from a 3D point to a 3D triangle. */
ZEO_ELEM_TRIXD_DIST_FROM_POINT( 3D )

/* check if a 3D point is inside of a 3D triangle.
 * Let s be the distance from the point to the plane of the triangle, and h the distance from the
 * projection of the point onto the plane to the line through an edge that the projection is outside
 * of. The distance from the point to the triangle is not less than sqrt( s^2 + h^2 ). If the
 * projection is inside of all the edges, the distance is exactly s. Hence, the closest point is
 * computed only if the projection is outside of some edges within the margin.
 * The relative rounding error of the normal vector is about DBL_EPSILON over the sine of the angles
 * of the triangle, which is amplified for a thin triangle. The closest point is computed for such a
 * triangle, in which the error exceeds zTOL. */
bool zTri3DPointIsInside(const zTri3D *tri, const zVec3D *point, double margin)
{
  zVec3D e[3], n, m, d;
  double l[3], a, s, h;
  bool is_outside = false;
  int i;

  if( margin <= 0 ) return false; /* a triangle has no inside area */
  for( i=0; i<3; i++ ){
    zVec3DSub( zTri3DVertNext(tri,i), zTri3DVert(tri,i), &e[i] );
    l[i] = zVec3DSqrNorm( &e[i] );
  }
  zVec3DOuterProd( &e[0], &e[1], &n );
  if( !( zTOL * ( a = zVec3DNorm( &n ) ) > DBL_EPSILON * zMax3( l[0], l[1], l[2] ) ) )
    return zTri3DDistFromPoint( tri, point ) < margin; /* thin or degenerate triangle */
  zVec3DDivDRC( &n, a ); /* unit normal vector */
  zVec3DSub( point, zTri3DVert(tri,0), &d );
  if( ( s = fabs( zVec3DInnerProd( &d, &n ) ) ) >= margin ) return false;
  for( i=0; i<3; i++ ){
    zVec3DOuterProd( &e[i], &n, &m ); /* outward normal of the edge with the length of the edge */
    zVec3DSub( point, zTri3DVert(tri,i), &d );
    if( ( h = zVec3DInnerProd( &d, &m ) ) > 0 ){ /* outside of the edge */
      h /= sqrt( l[i] );
      if( s*s + h*h >= margin*margin ) return false;
      is_outside = true;
    }
  }
  if( !is_outside ) return true;
  return zTri3DDistFromPoint( tri, point ) < margin;
}

/* volume of a 3D cone. */
double zTri3DConeVolume(const zTri3D *tri, const zVec3D *v)
{
  zVec3D v1, v2, v3;

  zVec3DSub( zTri3DVert(tri,0), v, &v1 );
  zVec3DSub( zTri3DVert(tri,1), v, &v2 );
  zVec3DSub( zTri3DVert(tri,2), v, &v3 );
  return zVec3DGrassmannProd( &v1, &v2, &v3 ) / 6;
}

/* barycenter of a 3D cone. */
zVec3D *zTri3DConeBarycenter(const zTri3D *tri, const zVec3D *v, zVec3D *c)
{
  zVec3DAdd( zTri3DVert(tri,0), zTri3DVert(tri,1), c );
  zVec3DAddDRC( c, zTri3DVert(tri,2) );
  zVec3DAddDRC( c, v );
  return zVec3DMulDRC( c, 0.25 );
}

/* inertia tensor of a 3D cone. */
zMat3D *zTri3DConeInertia(const zTri3D *tri, double density, zMat3D *i)
{
  int j;
  zMat3D m;
  zVec3D *v1, *v2;

  zMat3DZero( i );
  for( j=0; j<3; j++ ){
    v1 = zTri3DVert(tri,j);
    v2 = zTri3DVertNext(tri,j);
    _zVec3DTripleProdToMat3D( v1, v1, &m );
    _zMat3DSubDRC( i, &m );
    _zVec3DTripleProdToMat3D( v1, v2, &m );
    _zMat3DMulDRC( &m, 0.5 );
    _zMat3DSubDRC( i, &m );
    _zVec3DTripleProdToMat3D( v2, v1, &m );
    _zMat3DMulDRC( &m, 0.5 );
    _zMat3DSubDRC( i, &m );
  }
  zMat3DMulDRC( i, density * zVec3DGrassmannProd( zTri3DVert(tri,0), zTri3DVert(tri,1), zTri3DVert(tri,2) ) / 60 );
  return i;
}

/* print information of a 3D triangle to a file. */
void zTri3DFPrint(FILE *fp, const zTri3D *tri)
{
  if( !tri )
    fprintf( fp, "(null triangle)\n" );
  else{
    fprintf( fp, "vert: 0 " );
    zVec3DFPrint( fp, zTri3DVert(tri,0) );
    fprintf( fp, "vert: 1 " );
    zVec3DFPrint( fp, zTri3DVert(tri,1) );
    fprintf( fp, "vert: 2 " );
    zVec3DFPrint( fp, zTri3DVert(tri,2) );
    fprintf( fp, "norm: " );
    zVec3DFPrint( fp, zTri3DNorm(tri) );
  }
}

/* ********************************************************** */
/* 3D tetrahedron.
 * ********************************************************** */

/* initialize a 3D tetrahedron. */
zTetra3D *zTetra3DInit(zTetra3D *tetra)
{
  return zTetra3DCreate( tetra, NULL, NULL, NULL, NULL );
}

/* create a 3D tetrahedron. */
zTetra3D *zTetra3DCreate(zTetra3D *tetra, const zVec3D *v0, const zVec3D *v1, const zVec3D *v2, const zVec3D *v3)
{
  zTetra3DSetVert( tetra, 0, (zVec3D*)v0 );
  zTetra3DSetVert( tetra, 1, (zVec3D*)v1 );
  zTetra3DSetVert( tetra, 2, (zVec3D*)v2 );
  zTetra3DSetVert( tetra, 3, (zVec3D*)v3 );
  return tetra;
}

/* copy a 3D tetrahedron. */
zTetra3D *zTetra3DCopy(const zTetra3D *src, zTetra3D *dest)
{
  _zTetra3DCopy( src, dest );
  return dest;
}

/* set only the vertices of the i-th face of a 3D tetrahedron, which is opposite to the i-th vertex. */
static zTri3D *_zTetra3DFaceVert(const zTetra3D *tetra, int i, zTri3D *face)
{
  static const int id[4][3] = { { 1, 2, 3 }, { 0, 3, 2 }, { 0, 1, 3 }, { 0, 2, 1 } };

  zTri3DSetVert( face, 0, zTetra3DVert(tetra,id[i][0]) );
  zTri3DSetVert( face, 1, zTetra3DVert(tetra,id[i][1]) );
  zTri3DSetVert( face, 2, zTetra3DVert(tetra,id[i][2]) );
  return face;
}

/* face of a 3D tetrahedron. */
zTri3D *zTetra3DFace(const zTetra3D *tetra, int i, zTri3D *face)
{
  return zTri3DCalcNorm( _zTetra3DFaceVert( tetra, i, face ) ) ? face : NULL;
}

/* signed volume of a 3D tetrahedron. */
double zTetra3DSignedVolume(const zTetra3D *tetra)
{
  zTri3D base;
  return zTri3DConeVolume( _zTetra3DFaceVert( tetra, 0, &base ), zTetra3DVert(tetra,0) );
}

/* volume of a 3D tetrahedron. */
double zTetra3DVolume(const zTetra3D *tetra)
{
  return fabs( zTetra3DSignedVolume( tetra ) );
}

/* check if a 3D tetrahedron is degenerate.
 * The minimum height is that from the face of the maximum area. */
bool zTetra3DIsDegenerate(const zTetra3D *tetra, double tol)
{
  zTri3D face;
  double s, smax = 0;
  int i;

  for( i=0; i<4; i++ )
    if( ( s = zTri3DArea( _zTetra3DFaceVert( tetra, i, &face ) ) ) > smax ) smax = s;
  return 3 * zTetra3DVolume( tetra ) <= tol * smax;
}

/* barycenter of a 3D tetrahedron. */
zVec3D *zTetra3DBarycenter(const zTetra3D *tetra, zVec3D *c)
{
  zTri3D base;
  return zTri3DConeBarycenter( _zTetra3DFaceVert( tetra, 0, &base ), zTetra3DVert(tetra,0), c );
}

/* circumcenter of a 3D tetrahedron. */
zVec3D *zTetra3DCircumcenter(const zTetra3D *tetra, zVec3D *c)
{
  zVec3D e1, e2, e3, n1, n2, n3;
  double l1, l2, l3, det;

  _zVec3DSub( zTetra3DVert(tetra,1), zTetra3DVert(tetra,0), &e1 );
  _zVec3DSub( zTetra3DVert(tetra,2), zTetra3DVert(tetra,0), &e2 );
  _zVec3DSub( zTetra3DVert(tetra,3), zTetra3DVert(tetra,0), &e3 );
  l1 = _zVec3DSqrNorm( &e1 );
  l2 = _zVec3DSqrNorm( &e2 );
  l3 = _zVec3DSqrNorm( &e3 );
  _zVec3DOuterProd( &e2, &e3, &n1 );
  _zVec3DOuterProd( &e3, &e1, &n2 );
  _zVec3DOuterProd( &e1, &e2, &n3 );
  /* the triple product, namely, six times the volume of the tetrahedron, is compared with the
   * product of the lengths of the edges. */
  det = _zVec3DInnerProd( &e1, &n1 );
  if( !( fabs( det ) > zTOL * sqrt( l1 ) * sqrt( l2 ) * sqrt( l3 ) ) ) return NULL;
  _zVec3DMul( &n1, l1, c );
  _zVec3DCatDRC( c, l2, &n2 );
  _zVec3DCatDRC( c, l3, &n3 );
  _zVec3DDivDRC( c, 2 * det );
  _zVec3DAddDRC( c, zTetra3DVert(tetra,0) );
  return c;
}

/* incenter of a 3D tetrahedron, which is the mean of the vertices weighted by the areas of the
 * opposite faces. */
zVec3D *zTetra3DIncenter(const zTetra3D *tetra, zVec3D *c)
{
  zTri3D face;
  double s, sum = 0;
  int i;

  zVec3DZero( c );
  for( i=0; i<4; i++ ){
    sum += ( s = zTri3DArea( _zTetra3DFaceVert( tetra, i, &face ) ) );
    zVec3DCatDRC( c, s, zTetra3DVert(tetra,i) );
  }
  if( !( sum > 0 ) ) return NULL;
  return zVec3DDivDRC( c, sum );
}

/* contiguous vertex of a 3D tetrahedron to a 3D point. */
zVec3D *zTetra3DContigVert(const zTetra3D *tetra, const zVec3D *point, double *d)
{
  double dist, dist_min = HUGE_VAL;
  int i, i_min = 0;

  for( i=0; i<4; i++ )
    if( ( dist = zVec3DSqrDist( point, zTetra3DVert(tetra,i) ) ) < dist_min ){
      dist_min = dist;
      i_min = i;
    }
  if( d ) *d = sqrt( dist_min );
  return zTetra3DVert(tetra,i_min);
}

/* test if the closest point on a tetrahedron composed by four given 3D points to the origin is on a facet. */
static bool _zTetra3DClosestFromOrigin_TestTri(const zVec3D *vert0, const zVec3D *vert1, const zVec3D *vert2, double *s0, double *s1, double *s2, double *s3, zVec3D *closestpoint, double *dist_min)
{
  double dist;
  zVec3D cp;
  if( ( dist = zTri3DClosestFromOrigin( vert0, vert1, vert2, s0, s1, s2, &cp ) ) < *dist_min ){
    *s3 = 0;
    *dist_min = dist;
    zVec3DCopy( &cp, closestpoint );
    return true;
  }
  return false;
}

/* six times the signed volume of a tetrahedron composed of the origin and three 3D points, which is
 * computed from the difference vectors of the points to avoid the cancellation. */
static double _zTetra3DClosestFromOrigin_Volume(const zVec3D *vert0, const zVec3D *vert1, const zVec3D *vert2)
{
  zVec3D e1, e2;

  _zVec3DSub( vert1, vert0, &e1 );
  _zVec3DSub( vert2, vert0, &e2 );
  return zVec3DGrassmannProd( vert0, &e1, &e2 );
}

/* closest point on a tetrahedron composed by four given 3D points to the origin.
 * all facets are tested if the volume of the tetrahedron is within the rounding error, since the signs
 * of the coefficients are not reliable. */
double zTetra3DClosestFromOrigin(const zVec3D *vert0, const zVec3D *vert1, const zVec3D *vert2, const zVec3D *vert3, double *s0, double *s1, double *s2, double *s3, zVec3D *closestpoint)
{
  zVec3D e1, e2, e3;
  double s[4][4], det, dist_min = HUGE_VAL;
  int tri_case = -1;
  bool is_degenerate;

  _zVec3DSub( vert1, vert0, &e1 );
  _zVec3DSub( vert2, vert0, &e2 );
  _zVec3DSub( vert3, vert0, &e3 );
  det = zVec3DGrassmannProd( &e3, &e2, &e1 );
  is_degenerate = !( fabs( det ) > ZEO_ELEM_DEGENERATE_RTOL * zVec3DNorm(&e1) * zVec3DNorm(&e2) * zVec3DNorm(&e3) );
  *s0 = _zTetra3DClosestFromOrigin_Volume( vert3, vert2, vert1 );
  *s1 = _zTetra3DClosestFromOrigin_Volume( vert2, vert3, vert0 );
  *s2 = _zTetra3DClosestFromOrigin_Volume( vert1, vert0, vert3 );
  *s3 = _zTetra3DClosestFromOrigin_Volume( vert0, vert1, vert2 );
  if( ( is_degenerate || *s0 * det < 0 ) && _zTetra3DClosestFromOrigin_TestTri( vert1, vert2, vert3, &s[0][1], &s[0][2], &s[0][3], &s[0][0], closestpoint, &dist_min ) )
    tri_case = 0;
  if( ( is_degenerate || *s1 * det < 0 ) && _zTetra3DClosestFromOrigin_TestTri( vert2, vert3, vert0, &s[1][2], &s[1][3], &s[1][0], &s[1][1], closestpoint, &dist_min ) )
    tri_case = 1;
  if( ( is_degenerate || *s2 * det < 0 ) && _zTetra3DClosestFromOrigin_TestTri( vert3, vert0, vert1, &s[2][3], &s[2][0], &s[2][1], &s[2][2], closestpoint, &dist_min ) )
    tri_case = 2;
  if( ( is_degenerate || *s3 * det < 0 ) && _zTetra3DClosestFromOrigin_TestTri( vert0, vert1, vert2, &s[3][0], &s[3][1], &s[3][2], &s[3][3], closestpoint, &dist_min ) )
    tri_case = 3;
  if( tri_case == -1 ){
    det = *s0 + *s1 + *s2 + *s3;
    *s0 /= det;
    *s1 /= det;
    *s2 /= det;
    *s3 /= det;
    zVec3DZero( closestpoint );
    return 0;
  }
  *s0 = s[tri_case][0];
  *s1 = s[tri_case][1];
  *s2 = s[tri_case][2];
  *s3 = s[tri_case][3];
  return zVec3DNorm( closestpoint );
}

/* closest point on a 3D tetrahedron to a 3D point. */
double zTetra3DClosest(const zTetra3D *tetra, const zVec3D *point, zVec3D *closestpoint)
{
  zVec3D v[4];
  double dist, s[4];
  int i;

  for( i=0; i<4; i++ )
    zVec3DSub( zTetra3DVert(tetra,i), point, &v[i] );
  dist = zTetra3DClosestFromOrigin( &v[0], &v[1], &v[2], &v[3], &s[0], &s[1], &s[2], &s[3], closestpoint );
  zVec3DAddDRC( closestpoint, point );
  return dist;
}

/* signed closest point on the surface of a 3D tetrahedron to a 3D point. */
double zTetra3DSignedClosest(const zTetra3D *tetra, const zVec3D *point, zVec3D *closestpoint)
{
  zTri3D face;
  zVec3D cp;
  double d, dist;
  int i;

  if( ( dist = zTetra3DClosest( tetra, point, closestpoint ) ) > 0 ) return dist;
  for( dist=HUGE_VAL, i=0; i<4; i++ ){
    zTetra3DFace( tetra, i, &face ); /* the normal vector is zero if degenerate */
    if( ( d = zTri3DClosest( &face, point, &cp ) ) < dist ){
      dist = d;
      zVec3DCopy( &cp, closestpoint );
    }
  }
  return -dist;
}

/* distance from a 3D point to a 3D tetrahedron. */
double zTetra3DDistFromPoint(const zTetra3D *tetra, const zVec3D *point)
{
  zVec3D cp;
  return zTetra3DClosest( tetra, point, &cp );
}

/* signed distance from a 3D point to a 3D tetrahedron. */
double zTetra3DSignedDistFromPoint(const zTetra3D *tetra, const zVec3D *point)
{
  zVec3D cp;
  return zTetra3DSignedClosest( tetra, point, &cp );
}

/* check if a 3D point is inside of a 3D tetrahedron. */
bool zTetra3DPointIsInside(const zTetra3D *tetra, const zVec3D *point, double margin)
{
  return zTetra3DSignedDistFromPoint( tetra, point ) < margin;
}

/* inertia tensor about barycenter of a 3D tetrahedron from mass.
 * The second moment about the barycenter is one twentieth of the mass times the sum of those of the
 * vertices relative to the barycenter. */
zMat3D *zTetra3DBaryInertiaMass(const zTetra3D *tetra, double mass, zMat3D *inertia)
{
  zVec3D c, r;
  zMat3D m;
  int i;

  zTetra3DBarycenter( tetra, &c );
  zMat3DZero( inertia );
  for( i=0; i<4; i++ ){
    _zVec3DSub( zTetra3DVert(tetra,i), &c, &r );
    _zVec3DTripleProdToMat3D( &r, &r, &m );
    _zMat3DSubDRC( inertia, &m );
  }
  return zMat3DMulDRC( inertia, mass / 20 );
}

/* inertia tensor about barycenter of a 3D tetrahedron. */
zMat3D *zTetra3DBaryInertia(const zTetra3D *tetra, double density, zMat3D *inertia)
{
  return zTetra3DBaryInertiaMass( tetra, density * zTetra3DVolume( tetra ), inertia );
}

/* print information of a 3D tetrahedron to a file. */
void zTetra3DFPrint(FILE *fp, const zTetra3D *tetra)
{
  int i;

  if( !tetra ){
    fprintf( fp, "(null tetrahedron)\n" );
    return;
  }
  for( i=0; i<4; i++ ){
    fprintf( fp, "vert: %d ", i );
    zVec3DFPrint( fp, zTetra3DVert(tetra,i) );
  }
}
