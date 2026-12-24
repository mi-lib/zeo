/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_col - collision checking.
 */

#include <zeo/zeo_col.h>

/* check if convex hulls of two sets of 3D points are in collision with each other within a margin.
 * A margin, the absolute value of which is smaller than the tolerance of the GJK algorithm, is
 * equivalent to the tolerance with the same sign (negative for zero), since zGJK() returns the true
 * value and zGJKDepth() returns zero if the signed distance is within the tolerance. */
bool zColChkVec3DData(zVec3DData *data1, zVec3DData *data2, double margin, zVec3D *p1, zVec3D *p2)
{
  zVec3D _p1, _p2;

  if( margin <= 0 && !p1 && !p2 ) return zGJKIsPenetrated( data1, data2, -margin );
  if( !p1 ) p1 = &_p1;
  if( !p2 ) p2 = &_p2;
  return margin > 0 ?
    zGJK( data1, data2, p1, p2 ) || zVec3DSqrDist( p1, p2 ) < margin * margin :
    zGJKDepth( data1, data2, p1, p2 ) > -margin;
}

/* check if convex hulls of two arrays of 3D points are in collision with each other within a margin. */
bool zColChkVec3DArray(zVec3D v1[], int n1, zVec3D v2[], int n2, double margin, zVec3D *p1, zVec3D *p2)
{
  zVec3DArray array1, array2;
  zVec3DData data1, data2;

  zArrayAssign( &array1, n1, v1 );
  zArrayAssign( &array2, n2, v2 );
  zVec3DDataAssignArray( &data1, &array1 );
  zVec3DDataAssignArray( &data2, &array2 );
  return zColChkVec3DData( &data1, &data2, margin, p1, p2 );
}

/* separation of convex hulls of two sets of 3D points along an axis, which is negative if their
 * projections onto the axis overlap. -HUGE_VAL is returned for a zero axis. */
static double _zColChkVec3DArraySep(const zVec3D v1[], int n1, const zVec3D v2[], int n2, const zVec3D *a)
{
  double l, p, min1, max1, min2, max2;
  int i;

  if( ( l = zVec3DNorm( a ) ) == 0 ) return -HUGE_VAL;
  min1 = max1 = zVec3DInnerProd( &v1[0], a );
  for( i=1; i<n1; i++ ){
    if( ( p = zVec3DInnerProd( &v1[i], a ) ) < min1 ) min1 = p;
    if( p > max1 ) max1 = p;
  }
  min2 = max2 = zVec3DInnerProd( &v2[0], a );
  for( i=1; i<n2; i++ ){
    if( ( p = zVec3DInnerProd( &v2[i], a ) ) < min2 ) min2 = p;
    if( p > max2 ) max2 = p;
  }
  return _zMax( min2 - max1, min1 - max2 ) / l;
}

/* check if convex hulls of two sets of 3D points are in collision with each other within a margin.
 * The maximum separation of them along the given axes, which include the normal vectors of all faces
 * of the Minkowski difference of them, is the signed distance between them if it is non-positive
 * (separating axis theorem), and is a lower bound of the distance otherwise. In the latter case, the
 * distance is computed by the GJK algorithm only if the lower bound is less than the margin. */
static bool _zColChkVec3DArraySAT(zVec3D v1[], int n1, zVec3D v2[], int n2, const zVec3D a[], int na, double margin)
{
  double s, smax = -HUGE_VAL;
  int i;

  for( i=0; i<na; i++ ){
    if( ( s = _zColChkVec3DArraySep( v1, n1, v2, n2, &a[i] ) ) >= margin ) return false;
    if( s > smax ) smax = s;
  }
  return smax <= 0 ? smax < margin : zColChkVec3DArray( v1, n1, v2, n2, margin, NULL, NULL );
}

/* tolerance of the problem, namely, ZEO_COL_RTOL times the maximum norm of two sets of 3D points. */
static double _zColChkVec3DArrayTol(const zVec3D v1[], int n1, const zVec3D v2[], int n2)
{
  double l2, r2 = 0;
  int i;

  for( i=0; i<n1; i++ )
    if( ( l2 = _zVec3DSqrNorm( &v1[i] ) ) > r2 ) r2 = l2;
  for( i=0; i<n2; i++ )
    if( ( l2 = _zVec3DSqrNorm( &v2[i] ) ) > r2 ) r2 = l2;
  return ZEO_COL_RTOL * sqrt( r2 );
}

/* check if an edge and a plane are in collision with each other.
 * The signed distance between them is max(smin,-smax), where smin and smax are the minimum and
 * maximum signed distances of the endpoints of the edge from the plane, respectively. */
bool zColChkEdgePlane3D(const zEdge3D *edge, const zPlane3D *plane, double margin)
{
  double s0, s1;

  s0 = zPlane3DDistFromPoint( plane, zEdge3DVert(edge,0) );
  s1 = zPlane3DDistFromPoint( plane, zEdge3DVert(edge,1) );
  return _zMax( _zMin(s0,s1), -_zMax(s0,s1) ) < margin;
}

/* intersection of a convex polygon and 3D plane, where a vertex is regarded to be on the plane if the distance
 * from it to the plane is not larger than tol. A point and a line segment are dealt with as polygons with one
 * and two vertices, respectively. The number of the points is at most n, since each vertex provides at most
 * one point, namely, itself or the crossing point on the edge to the next vertex. */
static int _zIntersectVec3DArrayPlane3D(const zVec3D v[], int n, const zPlane3D *plane, double tol, zVec3D ip[])
{
  double s[6];
  int i, j, m = 0;

  for( i=0; i<n; i++ ){
    s[i] = zPlane3DDistFromPoint( plane, &v[i] );
    if( zIsTol( s[i], tol ) ) s[i] = 0;
  }
  for( i=0; i<n; i++ ){
    j = ( i + 1 ) % n;
    if( s[i] == 0 )
      zVec3DCopy( &v[i], &ip[m++] );
    else
    if( ( ( s[i] > 0 && s[j] < 0 ) || ( s[i] < 0 && s[j] > 0 ) ) && ( n > 2 || i == 0 ) )
      zVec3DInterDiv( &v[i], &v[j], s[i]/(s[i]-s[j]), &ip[m++] );
  }
  return m;
}

/* intersection between 3D edge and 3D plane. */
int zIntersectEdgePlane3D(const zEdge3D *edge, const zPlane3D *plane, zVec3D ip[])
{
  zVec3D v[2];

  zVec3DCopy( zEdge3DVert(edge,0), &v[0] );
  zVec3DCopy( zEdge3DVert(edge,1), &v[1] );
  return _zIntersectVec3DArrayPlane3D( v, 2, plane, _zColChkVec3DArrayTol( v, 2, zPlane3DOrg(plane), 1 ), ip );
}

/* intersection between two 3D planes */
int zIntersectPlane3D(const zPlane3D *plane1, const zPlane3D *plane2, zVec3D *origin, zLine3D *line)
{
  zVec3D d, dp;
  double n, det, s1, s2, k1, k2;

  zVec3DOuterProd( zPlane3DNorm(plane1), zPlane3DNorm(plane2), &d );
  zVec3DSub( zPlane3DOrg(plane1), zPlane3DOrg(plane2), &dp );
  if( zVec3DIsTiny( &d ) ){ /* exception */
    if( zIsTiny( zVec3DInnerProd( zPlane3DNorm(plane1), &dp ) ) ){
      ZRUNWARN( ZEO_ERR_COLCHK_PLANE_IDENT );
      return -1;
    }
    ZRUNWARN( ZEO_ERR_COLCHK_PLANE_PARALLEL );
    return 0;
  }
  zVec3DMid( zPlane3DOrg(plane1), zPlane3DOrg(plane2), origin );
  n = zVec3DInnerProd( zPlane3DNorm(plane1), zPlane3DNorm(plane2) );
  det = 2 * ( 1 - n * n );
  s1 = zVec3DInnerProd( zPlane3DNorm(plane1), &dp );
  s2 = zVec3DInnerProd( zPlane3DNorm(plane2), &dp );
  k1 = ( s1 + n * s2 ) / det;
  k2 =-( n * s1 + s2 ) / det;
  zVec3DCatDRC( origin, k1, zPlane3DNorm(plane1) );
  zVec3DCatDRC( origin, k2, zPlane3DNorm(plane2) );
  zLine3DCreate( line, origin, &d );
  return 1;
}

/* check if a plane and a triangle are in collision with each other.
 * The signed distance between them is max(smin,-smax), where smin and smax are the minimum and
 * maximum signed distances of the vertices of the triangle from the plane, respectively. */
bool zColChkTriPlane3D(const zTri3D *tri, const zPlane3D *plane, double margin)
{
  double s, smin, smax;
  int i;

  smin = smax = zPlane3DDistFromPoint( plane, zTri3DVert(tri,0) );
  for( i=1; i<3; i++ ){
    s = zPlane3DDistFromPoint( plane, zTri3DVert(tri,i) );
    if( s < smin ) smin = s;
    if( s > smax ) smax = s;
  }
  return _zMax( smin, -smax ) < margin;
}

/* intersection of 3D plane and triangle. */
int zIntersectTriPlane3D(const zTri3D *tri, const zPlane3D *plane, zVec3D ip[])
{
  zVec3D v[3];
  int i;

  for( i=0; i<3; i++ ) zVec3DCopy( zTri3DVert(tri,i), &v[i] );
  return _zIntersectVec3DArrayPlane3D( v, 3, plane, _zColChkVec3DArrayTol( v, 3, zPlane3DOrg(plane), 1 ), ip );
}

/* clip a convex polygon by a half space { x | a^T ( x - o ) >= 0 }, where a is a unit vector.
 * The vertices outside of the half space are consecutive due to the convexity, which are replaced by at
 * most two points on the boundary. Hence, the number of vertices increases at most by one. */
static int _zClipVec3DArray(zVec3D v[], int n, const zVec3D *o, const zVec3D *a, double tol)
{
  zVec3D d, tmp[6];
  double s[6];
  int i, i0, i1, m, imin = 0;

  for( i=0; i<n; i++ ){
    zVec3DSub( &v[i], o, &d );
    s[i] = zVec3DInnerProd( &d, a );
    if( s[i] < s[imin] ) imin = i;
  }
  if( n == 0 || s[imin] >= -tol ) return n;
  /* the first and the last of the consecutive vertices to be kept */
  for( i0=1; i0<n && s[(imin+i0)%n]<-tol; i0++ );
  if( i0 == n ) return 0;
  for( i1=n-1; s[(imin+i1)%n]<-tol; i1-- );
  for( m=0, i=i0; i<=i1; i++ )
    zVec3DCopy( &v[(imin+i)%n], &tmp[m++] );
  i = ( imin + i1 ) % n;
  if( s[i] > tol ){
    i1 = ( i + 1 ) % n;
    zVec3DInterDiv( &v[i1], &v[i], s[i1]/(s[i1]-s[i]), &tmp[m++] );
  }
  i = ( imin + i0 ) % n;
  if( s[i] > tol && n > 2 ){ /* the two boundary points are identical in the case of a line segment */
    i0 = ( i + n - 1 ) % n;
    zVec3DInterDiv( &v[i0], &v[i], s[i0]/(s[i0]-s[i]), &tmp[m++] );
  }
  for( i=0; i<m; i++ ) zVec3DCopy( &tmp[i], &v[i] );
  return m;
}

/* intersection of a convex polygon with n vertices (n<=3) and 3D triangle.
 * The polygon is firstly clipped by the three planes that stand on the edges of the triangle, and then, the
 * intersection of the rest and the identical plane of the triangle is found. In this order, whether they are on
 * the same plane is judged only in the area of the triangle, where the distance from the plane is accurate.
 * The number of the points is at most six, or not larger than n if n is less than three. v is overwritten,
 * the size of which has to be six if n is three. */
static int _zIntersectVec3DArrayTri3D(zVec3D v[], int n, const zTri3D *tri, double tol, zVec3D ip[])
{
  zPlane3D plane;
  zVec3D e, a;
  int i, m;

  if( !zTri3DToPlane3D( tri, &plane ) ) return 0;
  for( i=0; i<3; i++ ){
    zVec3DSub( zTri3DVertNext(tri,i), zTri3DVert(tri,i), &e );
    zVec3DOuterProd( zPlane3DNorm(&plane), &e, &a );
    zVec3DNormalizeDRC( &a, 0 );
    n = _zClipVec3DArray( v, n, zTri3DVert(tri,i), &a, tol );
  }
  n = _zIntersectVec3DArrayPlane3D( v, n, &plane, tol, ip );
  /* unify adjacent points at the same position */
  for( m=0, i=0; i<n; i++ )
    if( m == 0 || zVec3DDist( &ip[i], &ip[m-1] ) > tol ) zVec3DCopy( &ip[i], &ip[m++] );
  while( m > 1 && zVec3DDist( &ip[m-1], &ip[0] ) <= tol ) m--;
  return m;
}

/* check if an edge and a triangle are in collision with each other.
 * The candidate separating axes are the normal vector of the triangle, the outer products of the
 * edge and the edges of the triangle, and the axes perpendicular to the edges in the plane of the
 * triangle for the case where the edge is on the plane. */
bool zColChkEdgeTri3D(const zEdge3D *edge, const zTri3D *tri, double margin)
{
  zVec3D v1[2], v2[3], e, a[8];
  int i;

  zVec3DCopy( zEdge3DVert(edge,0), &v1[0] );
  zVec3DCopy( zEdge3DVert(edge,1), &v1[1] );
  for( i=0; i<3; i++ ) zVec3DCopy( zTri3DVert(tri,i), &v2[i] );
  zVec3DSub( &v1[1], &v1[0], &a[7] );
  zVec3DSub( &v2[1], &v2[0], &e );
  zVec3DSub( &v2[2], &v2[1], &a[0] );
  zVec3DOuterProd( &e, &a[0], &a[0] );
  if( zTri3DIsDegenerate( tri, _zColChkVec3DArrayTol( v1, 2, v2, 3 ) ) )
    return zColChkVec3DArray( v1, 2, v2, 3, margin, NULL, NULL );
  for( i=0; i<3; i++ ){
    zVec3DSub( &v2[(i+1)%3], &v2[i], &e );
    zVec3DOuterProd( &e, &a[7], &a[i+1] );
    zVec3DOuterProd( &a[0], &e, &a[i+4] );
  }
  zVec3DOuterProd( &a[0], &a[7], &a[7] );
  return _zColChkVec3DArraySAT( v1, 2, v2, 3, a, 8, margin );
}

/* intersection of 3D edge and triangle. */
int zIntersectEdgeTri3D(const zEdge3D *edge, const zTri3D *tri, zVec3D ip[])
{
  zVec3D v1[2], v2[3];
  int i;

  zVec3DCopy( zEdge3DVert(edge,0), &v1[0] );
  zVec3DCopy( zEdge3DVert(edge,1), &v1[1] );
  for( i=0; i<3; i++ ) zVec3DCopy( zTri3DVert(tri,i), &v2[i] );
  return _zIntersectVec3DArrayTri3D( v1, 2, tri, _zColChkVec3DArrayTol( v1, 2, v2, 3 ), ip );
}

/* check if two triangles are in collision with each other.
 * The candidate separating axes are the normal vectors of the triangles, the outer products of the
 * edges of them, and the axes perpendicular to the edges in the planes of the triangles for the case
 * where they are on the same plane. */
bool zColChkTri3D(const zTri3D *tri1, const zTri3D *tri2, double margin)
{
  zVec3D v1[3], v2[3], e1[3], e2[3], a[23];
  double tol;
  int i, j;

  for( i=0; i<3; i++ ){
    zVec3DCopy( zTri3DVert(tri1,i), &v1[i] );
    zVec3DCopy( zTri3DVert(tri2,i), &v2[i] );
  }
  for( i=0; i<3; i++ ){
    zVec3DSub( &v1[(i+1)%3], &v1[i], &e1[i] );
    zVec3DSub( &v2[(i+1)%3], &v2[i], &e2[i] );
  }
  zVec3DOuterProd( &e1[0], &e1[1], &a[0] );
  zVec3DOuterProd( &e2[0], &e2[1], &a[1] );
  tol = _zColChkVec3DArrayTol( v1, 3, v2, 3 );
  if( zTri3DIsDegenerate( tri1, tol ) || zTri3DIsDegenerate( tri2, tol ) )
    return zColChkVec3DArray( v1, 3, v2, 3, margin, NULL, NULL );
  for( i=0; i<3; i++ ){
    for( j=0; j<3; j++ )
      zVec3DOuterProd( &e1[i], &e2[j], &a[2+i*3+j] );
    zVec3DOuterProd( &a[0], &e1[i], &a[11+i] );
    zVec3DOuterProd( &a[1], &e1[i], &a[14+i] );
    zVec3DOuterProd( &a[0], &e2[i], &a[17+i] );
    zVec3DOuterProd( &a[1], &e2[i], &a[20+i] );
  }
  return _zColChkVec3DArraySAT( v1, 3, v2, 3, a, 23, margin );
}

/* ratio of the minimum height to the longest edge of a triangle given by three vertices, which is an index of
 * the accuracy of the normal vector. */
static double _zVec3DArrayTriAspect(const zVec3D v[])
{
  zVec3D e[3], n;
  double l2, l2max = 0;
  int i;

  for( i=0; i<3; i++ ){
    zVec3DSub( &v[(i+1)%3], &v[i], &e[i] );
    if( ( l2 = _zVec3DSqrNorm( &e[i] ) ) > l2max ) l2max = l2;
  }
  zVec3DOuterProd( &e[0], &e[1], &n );
  return l2max > 0 ? zVec3DNorm( &n ) / l2max : 0;
}

/* intersection of two 3D triangles. The thinner triangle is clipped by the other, the normal vector of which
 * is more accurate. */
int zIntersectTri3D(const zTri3D *tri1, const zTri3D *tri2, zVec3D ip[])
{
  zVec3D v1[6], v2[6];
  double tol;
  int i;

  for( i=0; i<3; i++ ){
    zVec3DCopy( zTri3DVert(tri1,i), &v1[i] );
    zVec3DCopy( zTri3DVert(tri2,i), &v2[i] );
  }
  tol = _zColChkVec3DArrayTol( v1, 3, v2, 3 );
  return _zVec3DArrayTriAspect( v1 ) > _zVec3DArrayTriAspect( v2 ) ?
    _zIntersectVec3DArrayTri3D( v2, 3, tri1, tol, ip ) :
    _zIntersectVec3DArrayTri3D( v1, 3, tri2, tol, ip );
}
