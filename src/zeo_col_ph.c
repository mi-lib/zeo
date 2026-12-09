/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_col_ph - collision checking: polyhedron.
 */

#include <zeo/zeo_col.h>

/* check if two polyhedra are in collision with each other.
 * The signed distance between the convex hulls of them is the distance between them found by the GJK
 * algorithm if they are apart from each other, and the negative of the penetration depth if they
 * intersect. The latter is compared with the margin only if the margin is not positive. */
bool zColChkPH3D(zPH3D *ph1, zPH3D *ph2, double margin, zVec3D *p1, zVec3D *p2)
{
  zVec3D _p1, _p2;
  zVec3DData data1, data2;

  if( p1 == NULL ) p1 = &_p1;
  if( p2 == NULL ) p2 = &_p2;
  zVec3DDataAssignArray( &data1, zPH3DVertArray(ph1) );
  zVec3DDataAssignArray( &data2, zPH3DVertArray(ph2) );
  if( margin <= 0 ) return _zGJKPenetrate( &data1, &data2, -margin, p1, p2 );
  return zGJK( &data1, &data2, p1, p2 ) || zVec3DSqrDist( p1, p2 ) < margin * margin;
}

/* intersection of convex polyhedra based on Muller-Preparata's algorithm:
 *   D. E. Muller and F. P. Preparata, Finding the Intersection of Two Convex Polyhedra, Theoretical
 *   Computer Science, 7(2):217-236, 1978.
 * The face planes of the polyhedra are transformed to points in the dual space with respect to a base
 * point inside of the intersection, namely, a plane n.(x-p)=d with a unit normal vector n is
 * transformed to a point q=n/d, where p is the base point and d>0 is the distance from it. Each face
 * of the convex hull of the dual points corresponds to a vertex of the intersection.
 *
 * The transformation is singular at d=0, and the accuracy of the computation in the dual space is
 * lost as the ratio of the size of the polyhedra to the minimum distance d grows. Hence, the base
 * point is chosen at the center of the largest ball inscribed in the intersection (the Chebyshev
 * center), which maximizes the minimum distance. In addition, the vertex corresponding to a face
 * (q1,q2,q3) of the convex hull in the dual space is computed as the intersection of the three
 * original planes q_i.(x-p)=1, namely,
 *   x - p = ( q1 x q2 + q2 x q3 + q3 x q1 ) / q1.(q2 x q3),
 * where the outer products are directly computed without differences of the dual points, so that
 * the accuracy does not depend on the distances of the planes from the base point. Note that it is
 * algebraically identical to the inverse transformation of the face, but the latter, in which the
 * normal vector of the face is computed from the differences of the dual points, loses the accuracy
 * if the intersection is thin. */

/* a face plane n.(x-c)<=b with a unit normal vector n, where c is the reference point. f is the
 * original face on the plane. */
typedef struct{
  zVec3D n;
  double b;
  zTri3D *f;
} zIntersectPH3DPlane;

/* solve a 4x4 linear equation a x = b by Gaussian elimination with partial pivoting. */
static bool _zIntersectPH3DSolve4(double a[4][4], double b[4], double x[4])
{
  double tmp, r;
  int i, j, k, p;

  for( k=0; k<4; k++ ){
    for( p=k, i=k+1; i<4; i++ )
      if( fabs( a[i][k] ) > fabs( a[p][k] ) ) p = i;
    if( a[p][k] == 0 ) return false;
    if( p != k ){
      for( j=0; j<4; j++ ){
        tmp = a[k][j]; a[k][j] = a[p][j]; a[p][j] = tmp;
      }
      tmp = b[k]; b[k] = b[p]; b[p] = tmp;
    }
    for( i=k+1; i<4; i++ ){
      r = a[i][k] / a[k][k];
      for( j=k; j<4; j++ ) a[i][j] -= r * a[k][j];
      b[i] -= r * b[k];
    }
  }
  for( k=3; k>=0; k-- ){
    for( tmp=b[k], j=k+1; j<4; j++ ) tmp -= a[k][j] * x[j];
    x[k] = tmp / a[k][k];
  }
  return true;
}

/* Chebyshev center of the intersection of half spaces, which is the solution x of the following
 * linear programming problem:
 *   t -> maximum, subject to n_i.x + t <= b_i.
 * It is solved via the dual problem:
 *   sum_i b_i y_i -> minimum, subject to sum_i n_i y_i = 0, sum_i y_i = 1, y_i >= 0,
 * which has only four equality constraints. The solution x and t are obtained from the final bases of
 * the simplex method, namely, the constraints of the original problem corresponding to the bases are
 * active. The minimum distance of x from the planes is put into rho, which is negative if x is
 * outside of the intersection. If the intersection is flat, the bases are degenerate and x is not
 * unique, so that the linear equation for the bases might be ill-conditioned, and rho is not reliable
 * in this case. rho is set for -HUGE_VAL if the bases are singular. */
static bool _zIntersectPH3DCenter(zIntersectPH3DPlane *plane, int m, zVec3D *x, double *rho)
{
  zMat a;
  zVec b, c;
  zLPTableau tab;
  double a4[4][4], b4[4], x4[4], d;
  int i, j, k;
  bool ret = false;

  a = zMatAlloc( 4, m );
  b = zVecAlloc( 4 );
  c = zVecAlloc( m );
  if( !a || !b || !c ) goto TERMINATE;
  for( i=0; i<m; i++ ){
    for( k=0; k<3; k++ )
      zMatSetElemNC( a, k, i, plane[i].n.e[k] );
    zMatSetElemNC( a, 3, i, 1 );
    zVecSetElemNC( c, i, plane[i].b );
  }
  zVecSetElemNC( b, 3, 1 );
  if( !zLPTableauCreate( &tab, a, b ) ) goto TERMINATE2;
  if( !zLPTableauFindFeasibleBase( &tab ) ) goto TERMINATE2;
  zVecSetSize( tab.c, m );
  zVecCopyNC( c, tab.c );
  if( !zLPTableauSimplex( &tab ) ) goto TERMINATE2;
  if( zIndexSizeNC(tab.ib) != 4 ) goto TERMINATE2; /* never happens for bounded polyhedra */
  for( k=0; k<4; k++ ){
    if( ( j = zIndexElemNC(tab.ib,k) ) >= m ) goto TERMINATE2;
    zVec3DCopy( &plane[j].n, (zVec3D *)a4[k] );
    a4[k][3] = 1;
    b4[k] = plane[j].b;
  }
  if( _zIntersectPH3DSolve4( a4, b4, x4 ) ){
    zVec3DCreate( x, x4[0], x4[1], x4[2] );
    /* the actual minimum distance of x from the planes */
    for( *rho=HUGE_VAL, i=0; i<m; i++ )
      if( ( d = plane[i].b - zVec3DInnerProd( &plane[i].n, x ) ) < *rho ) *rho = d;
  } else
    *rho = -HUGE_VAL; /* singular bases */
  ret = true;
 TERMINATE2:
  zLPTableauDestroy( &tab );
 TERMINATE:
  zMatFree( a );
  zVecFree( b );
  zVecFree( c );
  return ret;
}

/* reference point and size of two polyhedra, namely, the centroid of the vertices and the maximum
 * distance of the vertices from it. */
static double _zIntersectPH3DRef(zPH3D *ph1, zPH3D *ph2, zVec3D *c)
{
  double r = 0, d;
  int i;

  zVec3DZero( c );
  for( i=0; i<zPH3DVertNum(ph1); i++ ) zVec3DAddDRC( c, zPH3DVert(ph1,i) );
  for( i=0; i<zPH3DVertNum(ph2); i++ ) zVec3DAddDRC( c, zPH3DVert(ph2,i) );
  zVec3DDivDRC( c, zPH3DVertNum(ph1) + zPH3DVertNum(ph2) );
  for( i=0; i<zPH3DVertNum(ph1); i++ )
    if( ( d = zVec3DDist( zPH3DVert(ph1,i), c ) ) > r ) r = d;
  for( i=0; i<zPH3DVertNum(ph2); i++ )
    if( ( d = zVec3DDist( zPH3DVert(ph2,i), c ) ) > r ) r = d;
  return r;
}

/* six times the volume of a polyhedron, the vertices of which are taken relative to a reference
 * point c to avoid cancellation. */
static double _zIntersectPH3DVolume6(zPH3D *ph, zVec3D *c)
{
  zVec3D e[3], n;
  double v = 0;
  int i, j;

  for( i=0; i<zPH3DFaceNum(ph); i++ ){
    for( j=0; j<3; j++ ) zVec3DSub( zPH3DFaceVert(ph,i,j), c, &e[j] );
    zVec3DOuterProd( &e[1], &e[2], &n );
    v += zVec3DInnerProd( &e[0], &n );
  }
  return v;
}

/* face planes of a polyhedron with respect to a reference point c. Degenerate faces, the normal
 * vectors of which are the zero vector, are skipped. */
static int _zIntersectPH3DPlanes(zPH3D *ph, zVec3D *c, zIntersectPH3DPlane *plane)
{
  zVec3D d;
  int i, m = 0;

  for( i=0; i<zPH3DFaceNum(ph); i++ ){
    if( zVec3DIsTiny( zTri3DNorm(zPH3DFace(ph,i)) ) ) continue;
    zVec3DCopy( zTri3DNorm(zPH3DFace(ph,i)), &plane[m].n );
    zVec3DSub( zTri3DVert(zPH3DFace(ph,i),0), c, &d );
    plane[m].b = zVec3DInnerProd( &plane[m].n, &d );
    plane[m].f = zPH3DFace(ph,i);
    m++;
  }
  return m;
}

/* comparison of face planes in the lexicographic order of the normal vectors and the offsets. */
static int _zIntersectPH3DPlaneCmp(const void *p1, const void *p2)
{
  const zIntersectPH3DPlane *pl1 = (const zIntersectPH3DPlane *)p1, *pl2 = (const zIntersectPH3DPlane *)p2;
  int k;

  for( k=0; k<3; k++ ){
    if( pl1->n.e[k] < pl2->n.e[k] ) return -1;
    if( pl1->n.e[k] > pl2->n.e[k] ) return 1;
  }
  return pl1->b < pl2->b ? -1 : ( pl1->b > pl2->b ? 1 : 0 );
}

/* check if the vertices of the original face of a plane p2 are on another plane p1 within the
 * tolerance tol. */
static bool _zIntersectPH3DPlaneHasFace(zIntersectPH3DPlane *p1, zIntersectPH3DPlane *p2, zVec3D *c, double tol)
{
  zVec3D d;
  int j;

  for( j=0; j<3; j++ ){
    zVec3DSub( zTri3DVert(p2->f,j), c, &d );
    if( !zIsTol( zVec3DInnerProd( &p1->n, &d ) - p1->b, tol ) ) return false;
  }
  return true;
}

/* twice the area of the original face of a plane. */
static double _zIntersectPH3DPlaneArea2(zIntersectPH3DPlane *p)
{
  zVec3D e1, e2, n;

  zVec3DSub( zTri3DVert(p->f,1), zTri3DVert(p->f,0), &e1 );
  zVec3DSub( zTri3DVert(p->f,2), zTri3DVert(p->f,0), &e2 );
  return zVec3DNorm( zVec3DOuterProd( &e1, &e2, &n ) );
}

/* remove duplicate face planes, e.g., of coplanar triangles that form a face of a polyhedron. Two
 * planes are regarded as identical if the vertices of the original face of each are on the other
 * within the tolerance tol. Note that the normal vectors of thin triangles are not accurate, so that
 * the normal vectors of coplanar triangles are not compared directly. The plane of the larger
 * triangle, the normal vector of which is more accurate, is kept.
 * Duplicate planes make the problem of the Chebyshev center degenerate, and the linear equation for
 * the bases ill-conditioned. They also make degenerate faces of the convex hull in the dual space.
 * The planes are sorted in the lexicographic order of the normal vectors, and a plane is compared
 * with the preceding planes, the x-components of the normal vectors of which are close to its own
 * within ZEO_INTERSECT_PH3D_NORMAL_WINDOW. Parallel planes, e.g., of polyhedra in the same
 * orientation, are interleaved in the order, and it is not enough to compare adjacent ones. Some
 * duplicates might be missed if the normal vectors are too inaccurate. It does not matter, since it
 * is only for the robustness. */
#define ZEO_INTERSECT_PH3D_NORMAL_WINDOW 1.0e-6
static int _zIntersectPH3DPlaneUnique(zIntersectPH3DPlane *plane, int m, zVec3D *c, double tol)
{
  int i, k, n;

  if( m == 0 ) return 0;
  qsort( plane, m, sizeof(zIntersectPH3DPlane), _zIntersectPH3DPlaneCmp );
  for( n=1, i=1; i<m; i++ ){
    for( k=n-1; k>=0 && plane[i].n.c.x - plane[k].n.c.x <= ZEO_INTERSECT_PH3D_NORMAL_WINDOW; k-- )
      if( zVec3DInnerProd( &plane[i].n, &plane[k].n ) > 0 &&
          _zIntersectPH3DPlaneHasFace( &plane[k], &plane[i], c, tol ) &&
          _zIntersectPH3DPlaneHasFace( &plane[i], &plane[k], c, tol ) ) break;
    if( k >= 0 && plane[i].n.c.x - plane[k].n.c.x <= ZEO_INTERSECT_PH3D_NORMAL_WINDOW ){
      if( _zIntersectPH3DPlaneArea2( &plane[i] ) > _zIntersectPH3DPlaneArea2( &plane[k] ) )
        plane[k] = plane[i]; /* the order of n.x is kept within the window */
      continue;
    }
    plane[n++] = plane[i];
  }
  return n;
}

/* the vertex of the intersection corresponding to a face of the convex hull in the dual space with
 * respect to the base point, namely, the intersection of three planes q_i.x=1 for the vertices q_i of
 * the face. It returns the false value if the planes are degenerate within the tolerance. */
static bool _zIntersectPH3DVert(zTri3D *f, zVec3D *v)
{
  zVec3D *q1, *q2, *q3, p;
  double det;

  q1 = zTri3DVert(f,0); q2 = zTri3DVert(f,1); q3 = zTri3DVert(f,2);
  zVec3DOuterProd( q2, q3, &p );
  /* q1.(q2 x q3) / |q1||q2||q3| is the triple product of the unit normal vectors of the planes */
  if( fabs( ( det = zVec3DInnerProd( q1, &p ) ) ) <= zTOL * zVec3DNorm(q1) * zVec3DNorm(q2) * zVec3DNorm(q3) )
    return false;
  zVec3DCopy( &p, v );
  zVec3DAddDRC( v, zVec3DOuterProd( q1, q2, &p ) );
  zVec3DAddDRC( v, zVec3DOuterProd( q3, q1, &p ) );
  zVec3DDivDRC( v, det );
  return true;
}

/* root of a face in the union-find forest of faces. */
static int _zIntersectPH3DFaceRoot(int *parent, int f)
{
  int r;

  for( r=f; parent[r]!=r; r=parent[r] );
  while( parent[f] != r ){ /* path compression */
    int g = parent[f];
    parent[f] = r;
    f = g;
  }
  return r;
}

/* primal distance of a vertex v of the intersection from the plane q.y=1, both of which are relative
 * to the base point. */
#define _zIntersectPH3DPlaneDist(q,v) ( fabs( 1 - zVec3DInnerProd(q,v) ) / zVec3DNorm(q) )

/* intersection of the half spaces directly constructed from the convex hull ch in the dual space by
 * the polarity with respect to the base point:
 *  - a face of ch corresponds to a vertex of the intersection,
 *  - a vertex q of ch corresponds to a face of the intersection on the plane q.y=1, the outward
 *    normal vector of which is q/|q|,
 *  - the faces of ch around a vertex q in order correspond to the vertices of the face of q in order
 *    along its boundary.
 * If more than three planes pass through a vertex of the intersection, ch has coplanar faces there,
 * which give the identical vertex. Two faces of ch adjacent across an edge are merged if the vertex
 * of each is on the plane of the vertex of the other face that is not on the edge within the
 * tolerance tol.
 * vert is a workspace to store the vertices of the intersection relative to the base point x, which
 * is relative to the reference point c. It returns the false value if a face of ch is degenerate,
 * namely, its three planes do not meet at a unique point, or if ch is not a closed surface. */
static bool _zIntersectPH3DPolar(zPH3D *ch, zVec3D *c, zVec3D *x, double tol, zPH3D *phcol)
{
  zVec3D *vert = NULL, *q, *a, *b, area, e1, e2, n;
  int *corner = NULL, *head = NULL, *pos = NULL, *parent = NULL, *id = NULL, *poly = NULL;
  int nv, nf, i, j, k, f, g, deg, start, cur, step, nvcol, nfcol, np;
  bool ret = false;

  nv = zPH3DVertNum(ch);
  nf = zPH3DFaceNum(ch);
  vert = zAlloc( zVec3D, nf );
  corner = zAlloc( int, 3*nf );
  head = zAlloc( int, nv+1 );
  pos = zAlloc( int, nv );
  parent = zAlloc( int, nf );
  id = zAlloc( int, nf );
  poly = zAlloc( int, nf );
  if( !vert || !corner || !head || !pos || !parent || !id || !poly ){
    ZALLOCERROR();
    goto TERMINATE;
  }
  /* vertices of the intersection */
  for( f=0; f<nf; f++ ){
    if( !_zIntersectPH3DVert( zPH3DFace(ch,f), &vert[f] ) ) goto TERMINATE;
    parent[f] = f;
  }
  /* corners of the faces grouped by the vertices of ch (counting sort), where a corner k=3f+j is the
   * j-th vertex of the f-th face */
  for( i=0; i<=nv; i++ ) head[i] = 0;
  for( k=0; k<3*nf; k++ ){
    if( ( i = zPH3DFaceVert(ch,k/3,k%3) - zPH3DVertBuf(ch) ) < 0 || i >= nv ) goto TERMINATE;
    head[i+1]++;
  }
  for( i=0; i<nv; i++ ) head[i+1] += head[i];
  for( i=0; i<nv; i++ ) pos[i] = head[i];
  for( k=0; k<3*nf; k++ )
    corner[pos[zPH3DFaceVert(ch,k/3,k%3)-zPH3DVertBuf(ch)]++] = k;
/* the next and the previous vertices of a face at a corner */
#define _zIntersectPH3DCornerNext(k) zPH3DFaceVert(ch,(k)/3,((k)+1)%3)
#define _zIntersectPH3DCornerPrev(k) zPH3DFaceVert(ch,(k)/3,((k)+2)%3)
  /* merge faces giving the identical vertex */
  for( i=0; i<nv; i++ ){
    for( j=head[i]; j<head[i+1]; j++ ){
      a = _zIntersectPH3DCornerNext(corner[j]);
      /* the face adjacent across the edge (q,a) has the corner at q, the previous vertex of which is a */
      for( k=head[i]; k<head[i+1]; k++ )
        if( _zIntersectPH3DCornerPrev(corner[k]) == a ) break;
      if( k == head[i+1] ) goto TERMINATE; /* not a closed surface */
      f = corner[j] / 3;
      g = corner[k] / 3;
      b = _zIntersectPH3DCornerPrev(corner[j]); /* the vertex of f not on the edge */
      q = _zIntersectPH3DCornerNext(corner[k]); /* the vertex of g not on the edge */
      if( _zIntersectPH3DPlaneDist( q, &vert[f] ) <= tol && _zIntersectPH3DPlaneDist( b, &vert[g] ) <= tol )
        parent[_zIntersectPH3DFaceRoot(parent,f)] = _zIntersectPH3DFaceRoot(parent,g);
    }
  }
  /* indices of the vertices of the intersection */
  for( nvcol=0, f=0; f<nf; f++ ) id[f] = -1;
  for( f=0; f<nf; f++ )
    if( id[( g = _zIntersectPH3DFaceRoot(parent,f) )] < 0 ) id[g] = nvcol++;
  /* the number of faces of the intersection */
  for( nfcol=0, i=0; i<nv; i++ ){
    if( ( deg = head[i+1] - head[i] ) < 3 ) goto TERMINATE;
    /* the faces around a vertex of ch have to make a single cycle */
    for( np=0, step=1, start=cur=head[i]; ; step++ ){
      g = id[_zIntersectPH3DFaceRoot(parent,corner[cur]/3)];
      if( np == 0 || poly[np-1] != g ) poly[np++] = g;
      a = _zIntersectPH3DCornerNext(corner[cur]);
      for( k=head[i]; k<head[i+1]; k++ )
        if( _zIntersectPH3DCornerPrev(corner[k]) == a ) break;
      if( k == head[i+1] || step > deg ) goto TERMINATE;
      if( ( cur = k ) == start ) break;
    }
    if( step != deg ) goto TERMINATE;
    if( np > 1 && poly[np-1] == poly[0] ) np--;
    if( np >= 3 ) nfcol += np - 2;
  }
  if( nvcol < 4 || nfcol < 4 ) goto TERMINATE;
  if( !zPH3DAlloc( phcol, nvcol, nfcol ) ) goto TERMINATE;
  for( f=0; f<nf; f++ )
    if( ( g = _zIntersectPH3DFaceRoot(parent,f) ) == f ){
      zVec3DAdd( &vert[f], x, zPH3DVert(phcol,id[f]) );
      zVec3DAddDRC( zPH3DVert(phcol,id[f]), c );
    }
  /* faces of the intersection */
  for( nfcol=0, i=0; i<nv; i++ ){
    for( np=0, start=cur=head[i]; ; ){
      g = id[_zIntersectPH3DFaceRoot(parent,corner[cur]/3)];
      if( np == 0 || poly[np-1] != g ) poly[np++] = g;
      a = _zIntersectPH3DCornerNext(corner[cur]);
      for( k=head[i]; k<head[i+1]; k++ )
        if( _zIntersectPH3DCornerPrev(corner[k]) == a ) break;
      if( ( cur = k ) == start ) break;
    }
    if( np > 1 && poly[np-1] == poly[0] ) np--;
    if( np < 3 ) continue;
    q = zPH3DVert(ch,i);
    zVec3DDiv( q, zVec3DNorm(q), &n );
    /* the order of the vertices is checked by the area vector against the normal vector */
    for( zVec3DZero( &area ), j=1; j<np-1; j++ ){
      zVec3DSub( zPH3DVert(phcol,poly[j]), zPH3DVert(phcol,poly[0]), &e1 );
      zVec3DSub( zPH3DVert(phcol,poly[j+1]), zPH3DVert(phcol,poly[0]), &e2 );
      zVec3DAddDRC( &area, zVec3DOuterProd( &e1, &e2, &e1 ) );
    }
    for( j=1; j<np-1; j++, nfcol++ ){
      zTri3DSetVert( zPH3DFace(phcol,nfcol), 0, zPH3DVert(phcol,poly[0]) );
      if( zVec3DInnerProd( &area, &n ) >= 0 ){
        zTri3DSetVert( zPH3DFace(phcol,nfcol), 1, zPH3DVert(phcol,poly[j]) );
        zTri3DSetVert( zPH3DFace(phcol,nfcol), 2, zPH3DVert(phcol,poly[j+1]) );
      } else{
        zTri3DSetVert( zPH3DFace(phcol,nfcol), 1, zPH3DVert(phcol,poly[np-j]) );
        zTri3DSetVert( zPH3DFace(phcol,nfcol), 2, zPH3DVert(phcol,poly[np-j-1]) );
      }
      zTri3DSetNorm( zPH3DFace(phcol,nfcol), &n );
    }
  }
#undef _zIntersectPH3DCornerNext
#undef _zIntersectPH3DCornerPrev
  ret = true;
 TERMINATE:
  zFree( vert );
  zFree( corner );
  zFree( head );
  zFree( pos );
  zFree( parent );
  zFree( id );
  zFree( poly );
  return ret;
}

/* intersection of the half spaces given by the face planes with respect to the reference point c,
 * where the base point x relative to c is inside of the intersection. The dual points are the
 * vertices of the convex hull in the dual space, from which the intersection is directly constructed
 * by the polarity. If it fails due to a degenerate convex hull in the dual space, which happens for
 * thin intersections, the convex hull of the vertices of the intersection found from the faces of the
 * convex hull in the dual space is taken instead. */
static zPH3D *_zIntersectPH3DDual(zIntersectPH3DPlane *plane, int m, zVec3D *c, zVec3D *x, double tol, zPH3D *phcol)
{
  zVec3DData data;
  zVec3D v;
  zPH3D ch;
  int i;
  zPH3D *ret = NULL;

  zPH3DInit( &ch );
  /* dual transformation and the convex hull in the dual space */
  if( !zVec3DDataInitArray( &data, m ) ) return NULL;
  for( i=0; i<m; i++ )
    zVec3DDataAdd( &data, zVec3DMul( &plane[i].n, 1.0/( plane[i].b - zVec3DInnerProd( &plane[i].n, x ) ), &v ) );
  if( !zVec3DDataConvexHull( &data, &ch ) ) goto TERMINATE;
  zVec3DDataDestroy( &data );
  if( _zIntersectPH3DPolar( &ch, c, x, tol, phcol ) ){
    ret = phcol;
    goto TERMINATE2;
  }
  zPH3DDestroy( phcol );
  /* fallback: vertices of the intersection and their convex hull */
  if( !zVec3DDataInitArray( &data, zPH3DFaceNum(&ch) ) ) goto TERMINATE2;
  for( i=0; i<zPH3DFaceNum(&ch); i++ )
    if( _zIntersectPH3DVert( zPH3DFace(&ch,i), &v ) ){
      zVec3DAddDRC( &v, x );
      zVec3DDataAdd( &data, zVec3DAddDRC( &v, c ) );
    }
  ret = zVec3DDataConvexHull( &data, phcol );
 TERMINATE:
  zVec3DDataDestroy( &data );
 TERMINATE2:
  zPH3DDestroy( &ch );
  return ret;
}

/* intersection of convex polyhedra by Muller-Preparata's algorithm with the status. */
zIntersectStatus zIntersectPH3DStatus(zPH3D *ph1, zPH3D *ph2, zPH3D *phcol)
{
  zIntersectPH3DPlane *plane;
  zVec3D c, x;
  double r, rho;
  int m;
  zIntersectStatus status = ZEO_INTERSECT_FAILURE;

  zPH3DInit( phcol );
  if( zPH3DVertNum(ph1) == 0 || zPH3DVertNum(ph2) == 0 ) return ZEO_INTERSECT_EMPTY;
  r = _zIntersectPH3DRef( ph1, ph2, &c );
  /* quick rejection, where polyhedra touching each other within the tolerance are not rejected */
  if( !zColChkPH3D( ph1, ph2, zTOL * r, NULL, NULL ) ) return ZEO_INTERSECT_EMPTY;
  /* a flat polyhedron, the thickness of which is about zTOL*r or less, has no volume. The half spaces
   * of two flat polyhedra do not bound the intersection, and the linear programming problem below
   * would be unbounded. */
  if( fabs( _zIntersectPH3DVolume6( ph1, &c ) ) <= zTOL * r*r*r ||
      fabs( _zIntersectPH3DVolume6( ph2, &c ) ) <= zTOL * r*r*r ) return ZEO_INTERSECT_DEGENERATE;
  if( !( plane = zAlloc( zIntersectPH3DPlane, zPH3DFaceNum(ph1) + zPH3DFaceNum(ph2) ) ) ){
    ZALLOCERROR();
    return ZEO_INTERSECT_FAILURE;
  }
  /* the base point, which is relative to the reference point c */
  m = _zIntersectPH3DPlanes( ph1, &c, plane );
  m += _zIntersectPH3DPlanes( ph2, &c, plane+m );
  m = _zIntersectPH3DPlaneUnique( plane, m, &c, zTOL * r );
  if( !_zIntersectPH3DCenter( plane, m, &x, &rho ) ) goto TERMINATE;
  /* The polyhedra are not apart from each other beyond the tolerance after the quick rejection.
   * Hence, the intersection is solid if the base point x is found inside of the intersection beyond
   * the tolerance, which is directly certified by rho. Otherwise, it is degenerate. */
  if( rho <= zTOL * r )
    status = ZEO_INTERSECT_DEGENERATE;
  else if( _zIntersectPH3DDual( plane, m, &c, &x, zTOL * r, phcol ) )
    status = ZEO_INTERSECT_SOLID;
 TERMINATE:
  zFree( plane );
  return status;
}

/* intersection of convex polyhedra by Muller-Preparata's algorithm. */
zPH3D *zIntersectPH3D(zPH3D *ph1, zPH3D *ph2, zPH3D *phcol)
{
  return zIntersectPH3DStatus( ph1, ph2, phcol ) == ZEO_INTERSECT_SOLID ? phcol : NULL;
}
