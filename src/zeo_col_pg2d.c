/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_col_pg2d - collision checking: polygons.
 */

#include <zeo/zeo_col.h>

/* intersection of convex polygons based on a two-dimensional version of Muller-Preparata's
 * algorithm:
 *   D. E. Muller and F. P. Preparata, Finding the Intersection of Two Convex Polyhedra, Theoretical
 *   Computer Science, 7(2):217-236, 1978.
 * The edge lines of the polygons are transformed to points in the dual space with respect to a base
 * point inside of the intersection, namely, a line n.(x-p)=d with a unit normal vector n is
 * transformed to a point q=n/d, where p is the base point and d>0 is the distance from it. Each edge
 * of the convex hull of the dual points corresponds to a vertex of the intersection. Since the
 * vertices of the convex hull are in counterclockwise order, the vertices of the intersection are
 * obtained in order from the pairs of adjacent vertices of the convex hull, and the convex hull of
 * them does not need to be taken again.
 *
 * The base point is the center of the largest disk inscribed in the intersection (the Chebyshev
 * center) in the same way with zIntersectPH3D(). See zeo_col_ph3d.c for the details. */

/* an edge line n.(x-c)<=b with a unit outward normal vector n, where c is the reference point. */
typedef struct{
  zVec2D n;
  double b;
} zIntersectPG2DLine;

/* reference point and size of two polygons, namely, the centroid of the vertices and the maximum
 * distance of the vertices from it. */
static double _zIntersectPG2DRef(const zPG2D *pg1, const zPG2D *pg2, zVec2D *c)
{
  double r = 0, d;
  int i;

  zVec2DZero( c );
  for( i=0; i<zPG2DVertNum(pg1); i++ ) zVec2DAddDRC( c, zPG2DVert(pg1,i) );
  for( i=0; i<zPG2DVertNum(pg2); i++ ) zVec2DAddDRC( c, zPG2DVert(pg2,i) );
  zVec2DDivDRC( c, zPG2DVertNum(pg1) + zPG2DVertNum(pg2) );
  for( i=0; i<zPG2DVertNum(pg1); i++ )
    if( ( d = zVec2DDist( zPG2DVert(pg1,i), c ) ) > r ) r = d;
  for( i=0; i<zPG2DVertNum(pg2); i++ )
    if( ( d = zVec2DDist( zPG2DVert(pg2,i), c ) ) > r ) r = d;
  return r;
}

/* twice the signed area of a polygon, which is positive if the vertices are in counterclockwise
 * order. The vertices are taken relative to the first one to avoid cancellation. */
static double _zIntersectPG2DArea2(const zPG2D *pg)
{
  zVec2D e1, e2;
  double s = 0;
  int i;

  for( i=1; i<zPG2DVertNum(pg)-1; i++ ){
    zVec2DSub( zPG2DVert(pg,i), zPG2DVert(pg,0), &e1 );
    zVec2DSub( zPG2DVert(pg,i+1), zPG2DVert(pg,0), &e2 );
    s += zVec2DOuterProd( &e1, &e2 );
  }
  return s;
}

/* check if two sets of 2D points are apart from each other by a margin or more, namely, the distance
 * between their convex hulls is not less than the margin. The points are lifted to the xy-plane in
 * 3D, and the GJK algorithm is applied. */
static bool _zIntersectPG2DApart(const zPG2D *pg1, const zPG2D *pg2, double margin, bool *apart)
{
  zVec3D *v;
  int i, n1, n2;

  n1 = zPG2DVertNum(pg1);
  n2 = zPG2DVertNum(pg2);
  if( !( v = zAlloc( zVec3D, n1 + n2 ) ) ){
    ZALLOCERROR();
    return false;
  }
  for( i=0; i<n1; i++ ) zVec3DCreate( &v[i], zPG2DVert(pg1,i)->c.x, zPG2DVert(pg1,i)->c.y, 0 );
  for( i=0; i<n2; i++ ) zVec3DCreate( &v[n1+i], zPG2DVert(pg2,i)->c.x, zPG2DVert(pg2,i)->c.y, 0 );
  *apart = !zColChkVec3DArray( v, n1, v+n1, n2, margin, NULL, NULL );
  zFree( v );
  return true;
}

/* edge lines of a polygon with respect to a reference point c. sign is 1 if the vertices are in
 * counterclockwise order, and -1 otherwise. Degenerate edges, the lengths of which are not larger than
 * tol, are skipped, since the normal vector of an edge between almost duplicate vertices is
 * meaningless, and the half plane of it might cut off the polygon. */
static int _zIntersectPG2DLines(const zPG2D *pg, const zVec2D *c, double sign, double tol, zIntersectPG2DLine *line)
{
  zVec2D e, d;
  double l;
  int i, m = 0;

  for( i=0; i<zPG2DVertNum(pg); i++ ){
    zVec2DSub( zPG2DVert(pg,(i+1)%zPG2DVertNum(pg)), zPG2DVert(pg,i), &e );
    if( ( l = zVec2DNorm( &e ) ) <= tol ) continue;
    zVec2DCreate( &line[m].n, sign*e.c.y/l, -sign*e.c.x/l );
    zVec2DSub( zPG2DVert(pg,i), c, &d );
    line[m].b = zVec2DInnerProd( &line[m].n, &d );
    m++;
  }
  return m;
}

/* comparison of edge lines in the lexicographic order of the normal vectors and the offsets. */
static int _zIntersectPG2DLineCmp(const void *l1, const void *l2)
{
  const zIntersectPG2DLine *ln1 = (const zIntersectPG2DLine *)l1, *ln2 = (const zIntersectPG2DLine *)l2;
  int k;

  for( k=0; k<2; k++ ){
    if( ln1->n.e[k] < ln2->n.e[k] ) return -1;
    if( ln1->n.e[k] > ln2->n.e[k] ) return 1;
  }
  return ln1->b < ln2->b ? -1 : ( ln1->b > ln2->b ? 1 : 0 );
}

/* remove duplicate edge lines, e.g., of edges shared by the polygons, within the tolerance tol of
 * the offsets, in the same way with _zIntersectPH3DPlaneUnique() in zeo_col_ph3d.c. */
static int _zIntersectPG2DLineUnique(zIntersectPG2DLine *line, int m, double tol)
{
  int i, n;

  if( m == 0 ) return 0;
  qsort( line, m, sizeof(zIntersectPG2DLine), _zIntersectPG2DLineCmp );
  for( n=1, i=1; i<m; i++ ){
    if( zVec2DEqual( &line[i].n, &line[n-1].n ) && zIsTol( line[i].b - line[n-1].b, tol ) ) continue;
    line[n++] = line[i];
  }
  return n;
}

/* solve a 3x3 linear equation a x = b by Gaussian elimination with partial pivoting. */
static bool _zIntersectPG2DSolve3(double a[3][3], double b[3], double x[3])
{
  double tmp, r;
  int i, j, k, p;

  for( k=0; k<3; k++ ){
    for( p=k, i=k+1; i<3; i++ )
      if( fabs( a[i][k] ) > fabs( a[p][k] ) ) p = i;
    if( a[p][k] == 0 ) return false;
    if( p != k ){
      for( j=0; j<3; j++ ){
        tmp = a[k][j]; a[k][j] = a[p][j]; a[p][j] = tmp;
      }
      tmp = b[k]; b[k] = b[p]; b[p] = tmp;
    }
    for( i=k+1; i<3; i++ ){
      r = a[i][k] / a[k][k];
      for( j=k; j<3; j++ ) a[i][j] -= r * a[k][j];
      b[i] -= r * b[k];
    }
  }
  for( k=2; k>=0; k-- ){
    for( tmp=b[k], j=k+1; j<3; j++ ) tmp -= a[k][j] * x[j];
    x[k] = tmp / a[k][k];
  }
  return true;
}

/* Chebyshev center of the intersection of half planes, which is the solution x of the following
 * linear programming problem:
 *   t -> maximum, subject to n_i.x + t <= b_i.
 * It is solved via the dual problem:
 *   sum_i b_i y_i -> minimum, subject to sum_i n_i y_i = 0, sum_i y_i = 1, y_i >= 0,
 * which has only three equality constraints. x and t are obtained from the final bases. The minimum
 * distance of x from the lines is put into rho. rho is not reliable if the intersection is
 * degenerate, since x is not unique, and it is set for -HUGE_VAL if the bases are singular. */
static bool _zIntersectPG2DCenter(zIntersectPG2DLine *line, int m, zVec2D *x, double *rho)
{
  zMat a;
  zVec b, c;
  zLPTableau tab;
  double a3[3][3], b3[3], x3[3], d;
  int i, j, k;
  bool ret = false;

  a = zMatAlloc( 3, m );
  b = zVecAlloc( 3 );
  c = zVecAlloc( m );
  if( !a || !b || !c ) goto TERMINATE;
  for( i=0; i<m; i++ ){
    for( k=0; k<2; k++ )
      zMatSetElemNC( a, k, i, line[i].n.e[k] );
    zMatSetElemNC( a, 2, i, 1 );
    zVecSetElemNC( c, i, line[i].b );
  }
  zVecSetElemNC( b, 2, 1 );
  if( !zLPTableauCreate( &tab, a, b ) ) goto TERMINATE2;
  if( !zLPTableauFindFeasibleBase( &tab ) ) goto TERMINATE2;
  zLPTableauSetC( &tab, c );
  if( !zLPTableauSimplex( &tab ) ) goto TERMINATE2;
  if( zIndexSizeNC(tab.ib) != 3 ) goto TERMINATE2; /* never happens for bounded polygons */
  for( k=0; k<3; k++ ){
    if( ( j = zIndexElemNC(tab.ib,k) ) >= m ) goto TERMINATE2;
    a3[k][0] = line[j].n.c.x;
    a3[k][1] = line[j].n.c.y;
    a3[k][2] = 1;
    b3[k] = line[j].b;
  }
  if( _zIntersectPG2DSolve3( a3, b3, x3 ) ){
    zVec2DCreate( x, x3[0], x3[1] );
    /* the actual minimum distance of x from the lines */
    for( *rho=HUGE_VAL, i=0; i<m; i++ )
      if( ( d = line[i].b - zVec2DInnerProd( &line[i].n, x ) ) < *rho ) *rho = d;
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

/* intersection of the half planes given by the edge lines with respect to the reference point c,
 * where the base point x relative to c is inside of the intersection. The vertex of the intersection
 * corresponding to an edge (q1,q2) of the convex hull in the dual space is the intersection of the
 * two lines q1.y=1 and q2.y=1, namely, y = ( q2.y-q1.y, q1.x-q2.x ) / ( q1 x q2 ). */
static zPG2D *_zIntersectPG2DDual(zIntersectPG2DLine *line, int m, const zVec2D *c, const zVec2D *x, zPG2D *pgcol)
{
  zVec2DData data;
  zVec2D v, *vert = NULL, *q1, *q2;
  zPG2D ch;
  double det;
  int i, n;
  zPG2D *ret = NULL;

  zPG2DInit( &ch );
  /* dual transformation and the convex hull in the dual space */
  if( !zVec2DDataInitArray( &data, m ) ) return NULL;
  for( i=0; i<m; i++ )
    zVec2DDataAdd( &data, zVec2DMul( &line[i].n, 1.0/( line[i].b - zVec2DInnerProd( &line[i].n, x ) ), &v ) );
  if( !zVec2DDataConvexHull( &data, &ch ) ) goto TERMINATE;
  /* vertices of the intersection */
  if( !( vert = zAlloc( zVec2D, zPG2DVertNum(&ch) ) ) ){
    ZALLOCERROR();
    goto TERMINATE;
  }
  for( n=0, i=0; i<zPG2DVertNum(&ch); i++ ){
    q1 = zPG2DVert(&ch,i);
    q2 = zPG2DVert(&ch,(i+1)%zPG2DVertNum(&ch));
    /* q1 x q2 / |q1||q2| is the sine of the angle between the normal vectors of the lines */
    if( fabs( ( det = zVec2DOuterProd( q1, q2 ) ) ) <= zTOL * zVec2DNorm(q1) * zVec2DNorm(q2) )
      continue;
    zVec2DCreate( &vert[n], ( q2->c.y - q1->c.y ) / det + x->c.x + c->c.x,
                            ( q1->c.x - q2->c.x ) / det + x->c.y + c->c.y );
    n++;
  }
  if( n < 3 || !zPG2DAlloc( pgcol, n, n-2 ) ) goto TERMINATE;
  for( i=0; i<n; i++ ) zVec2DCopy( &vert[i], zPG2DVert(pgcol,i) );
  for( i=0; i<n-2; i++ )
    zTri2DCreate( zPG2DFace(pgcol,i), zPG2DVert(pgcol,0), zPG2DVert(pgcol,i+1), zPG2DVert(pgcol,i+2) );
  ret = pgcol;
 TERMINATE:
  zFree( vert );
  zPG2DDestroy( &ch );
  zVec2DDataDestroy( &data );
  return ret;
}

/* intersection of convex polygons by Muller-Preparata's algorithm with the status. */
zIntersectStatus zIntersectPG2DStatus(const zPG2D *pg1, const zPG2D *pg2, zPG2D *pgcol)
{
  zIntersectPG2DLine *line;
  zVec2D c, x;
  double r, rho, a1, a2, tol;
  int m;
  bool apart;
  zIntersectStatus status = ZEO_INTERSECT_FAILURE;

  zPG2DInit( pgcol );
  if( zPG2DVertNum(pg1) == 0 || zPG2DVertNum(pg2) == 0 ) return ZEO_INTERSECT_EMPTY;
  if( ( r = _zIntersectPG2DRef( pg1, pg2, &c ) ) == 0 )
    return ZEO_INTERSECT_DEGENERATE; /* all vertices coincide */
  /* quick rejection, where polygons touching each other within the tolerance are not rejected */
  if( !_zIntersectPG2DApart( pg1, pg2, zTOL * r, &apart ) ) return ZEO_INTERSECT_FAILURE;
  if( apart ) return ZEO_INTERSECT_EMPTY;
  /* a segment or a point has no area */
  a1 = _zIntersectPG2DArea2( pg1 );
  a2 = _zIntersectPG2DArea2( pg2 );
  if( fabs( a1 ) <= zTOL * r * r || fabs( a2 ) <= zTOL * r * r ) return ZEO_INTERSECT_DEGENERATE;
  if( !( line = zAlloc( zIntersectPG2DLine, zPG2DVertNum(pg1) + zPG2DVertNum(pg2) ) ) ){
    ZALLOCERROR();
    return ZEO_INTERSECT_FAILURE;
  }
  /* tolerance of the lengths of edges, where the latter is for the rounding errors of the vertices of
   * polygons far from the origin */
  tol = _zMax( zTOL * r, ZEO_COL_RTOL * ( r + zVec2DNorm( &c ) ) );
  /* the base point, which is relative to the reference point c */
  m = _zIntersectPG2DLines( pg1, &c, a1 > 0 ? 1 : -1, tol, line );
  m += _zIntersectPG2DLines( pg2, &c, a2 > 0 ? 1 : -1, tol, line+m );
  m = _zIntersectPG2DLineUnique( line, m, zTOL * r );
  if( !_zIntersectPG2DCenter( line, m, &x, &rho ) ) goto TERMINATE;
  /* the polygons are not apart from each other beyond the tolerance after the quick rejection.
   * Hence, the intersection has an area if the base point x is found inside of the intersection
   * beyond the tolerance, which is directly certified by rho. Otherwise, it is degenerate. */
  if( rho <= zTOL * r )
    status = ZEO_INTERSECT_DEGENERATE;
  else if( _zIntersectPG2DDual( line, m, &c, &x, pgcol ) )
    status = ZEO_INTERSECT_SOLID;
 TERMINATE:
  zFree( line );
  return status;
}

/* intersection of convex polygons by Muller-Preparata's algorithm. */
zPG2D *zIntersectPG2D(const zPG2D *pg1, const zPG2D *pg2, zPG2D *pgcol)
{
  return zIntersectPG2DStatus( pg1, pg2, pgcol ) == ZEO_INTERSECT_SOLID ? pgcol : NULL;
}
