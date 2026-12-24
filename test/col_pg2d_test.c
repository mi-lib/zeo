#include <zeo/zeo_col.h>

#define N 1000

/* a polygon of given vertices, of which faces are not made. */
void create_pg(zPG2D *pg, const zVec2D v[], int n)
{
  int i;

  zPG2DAlloc( pg, n, 0 );
  for( i=0; i<n; i++ ) zVec2DCopy( &v[i], zPG2DVert(pg,i) );
}

/* twice the signed area of a polygon given by vertices. */
double area2(const zVec2D v[], int n)
{
  zVec2D e1, e2;
  double s = 0;
  int i;

  for( i=1; i<n-1; i++ ){
    zVec2DSub( &v[i], &v[0], &e1 );
    zVec2DSub( &v[i+1], &v[0], &e2 );
    s += zVec2DOuterProd( &e1, &e2 );
  }
  return s;
}

/* reverse the order of vertices. */
void reverse(zVec2D v[], int n)
{
  zVec2D tmp;
  int i;

  for( i=0; i<n/2; i++ ){
    zVec2DCopy( &v[i], &tmp );
    zVec2DCopy( &v[n-1-i], &v[i] );
    zVec2DCopy( &tmp, &v[n-1-i] );
  }
}

/* intersection of two convex polygons by Sutherland-Hodgman's clipping, where both are in
 * counterclockwise order. The result is put into out, and the number of its vertices is returned. */
int clip(const zVec2D s[], int ns, const zVec2D c[], int nc, zVec2D out[])
{
  zVec2D in[256], e, d1, d2;
  double s1, s2;
  int i, j, n, nin;

  for( i=0; i<ns; i++ ) zVec2DCopy( &s[i], &out[i] );
  n = ns;
  for( j=0; j<nc && n>0; j++ ){
    for( i=0; i<n; i++ ) zVec2DCopy( &out[i], &in[i] );
    nin = n;
    zVec2DSub( &c[(j+1)%nc], &c[j], &e );
    for( n=0, i=0; i<nin; i++ ){
      zVec2DSub( &in[i], &c[j], &d1 );
      zVec2DSub( &in[(i+1)%nin], &c[j], &d2 );
      s1 = zVec2DOuterProd( &e, &d1 );
      s2 = zVec2DOuterProd( &e, &d2 );
      if( s1 >= 0 ) zVec2DCopy( &in[i], &out[n++] );
      if( ( s1 >= 0 ) != ( s2 >= 0 ) )
        zVec2DInterDiv( &in[i], &in[(i+1)%nin], s1/(s1-s2), &out[n++] );
    }
  }
  return n;
}

/* a random convex polygon, the vertices of which are in counterclockwise order. */
int random_convex(zVec2D v[], double cx, double cy, double size)
{
  zVec2DData data;
  zVec2D p;
  zPG2D ch;
  int i, n;

  zVec2DDataInitList( &data );
  n = zRandI( 3, 20 );
  for( i=0; i<n; i++ ){
    zVec2DCreate( &p, cx + size*zRandF(-1,1), cy + size*zRandF(-1,1) );
    zVec2DDataAdd( &data, &p );
  }
  zVec2DDataConvexHull( &data, &ch );
  n = zPG2DVertNum(&ch);
  for( i=0; i<n; i++ ) zVec2DCopy( zPG2DVert(&ch,i), &v[i] );
  zPG2DDestroy( &ch );
  zVec2DDataDestroy( &data );
  return n;
}

/* check if a polygon is in counterclockwise order and its faces fan out from the first vertex. */
bool check_output(const zPG2D *pg)
{
  int i;

  if( zPG2DFaceNum(pg) != zPG2DVertNum(pg) - 2 ) return false;
  if( area2( zPG2DVertBuf(pg), zPG2DVertNum(pg) ) <= 0 ) return false;
  for( i=0; i<zPG2DFaceNum(pg); i++ )
    if( zPG2DFaceVert(pg,i,0) != zPG2DVert(pg,0) ||
        zPG2DFaceVert(pg,i,1) != zPG2DVert(pg,i+1) ||
        zPG2DFaceVert(pg,i,2) != zPG2DVert(pg,i+2) ) return false;
  return true;
}

/* random pairs of convex polygons compared with Sutherland-Hodgman's clipping. */
void assert_intersect_pg2d_random(void)
{
  zVec2D v1[32], v2[32], vc[256];
  zPG2D pg1, pg2, pgcol;
  int i, n1, n2, nc;
  double area_ref, scale;
  zIntersectStatus status;
  bool result = true;

  for( i=0; i<N; i++ ){
    scale = pow( 10, zRandF(-3,3) );
    n1 = random_convex( v1, 0, 0, scale );
    n2 = random_convex( v2, scale*zRandF(-2,2), scale*zRandF(-2,2), scale );
    nc = clip( v1, n1, v2, n2, vc );
    area_ref = nc >= 3 ? 0.5 * area2( vc, nc ) : 0;
    if( i % 2 ) reverse( v1, n1 ); /* clockwise input */
    if( i % 3 == 0 ) reverse( v2, n2 );
    create_pg( &pg1, v1, n1 );
    create_pg( &pg2, v2, n2 );
    status = zIntersectPG2DStatus( &pg1, &pg2, &pgcol );
    if( area_ref > 1.0e-6 * scale * scale ){
      if( status != ZEO_INTERSECT_SOLID || !check_output( &pgcol ) ||
          fabs( 0.5 * area2( zPG2DVertBuf(&pgcol), zPG2DVertNum(&pgcol) ) - area_ref ) > 1.0e-10 * scale * scale ){
        eprintf( "#%d: status %d, area %g (expected %g)\n", i, status, zPG2DVertNum(&pgcol) >= 3 ? 0.5 * area2( zPG2DVertBuf(&pgcol), zPG2DVertNum(&pgcol) ) : 0, area_ref );
        result = false;
      }
    } else
    if( area_ref == 0 && nc == 0 ){
      if( status != ZEO_INTERSECT_EMPTY && status != ZEO_INTERSECT_DEGENERATE ) result = false;
    }
    zPG2DDestroy( &pgcol );
    zPG2DDestroy( &pg1 );
    zPG2DDestroy( &pg2 );
  }
  zAssert( zIntersectPG2DStatus (random), result );
}

/* a unit square and the one shifted, which are rotated, translated and scaled. */
void square(zVec2D v[], double sx, double sy, double theta, double offset, double scale)
{
  double c, s;
  int i;

  zVec2DCreate( &v[0], sx, sy );
  zVec2DCreate( &v[1], sx+1, sy );
  zVec2DCreate( &v[2], sx+1, sy+1 );
  zVec2DCreate( &v[3], sx, sy+1 );
  c = cos( theta ); s = sin( theta );
  for( i=0; i<4; i++ )
    zVec2DCreate( &v[i], ( c*v[i].c.x - s*v[i].c.y + offset ) * scale, ( s*v[i].c.x + c*v[i].c.y - offset ) * scale );
}

void assert_intersect_pg2d_status(void)
{
  zVec2D v1[4], v2[4];
  zPG2D pg1, pg2, pgcol;
  double sx, sy, theta, offset, scale, area;
  int i, j, k;
  zIntersectStatus status, expected;
  bool result[6];

  for( k=0; k<6; k++ ){
    result[k] = true;
    for( i=0; i<N; i++ ){
      scale = pow( 10, zRandF(-6,6) );
      offset = i % 2 ? 1.0e3 : 0;
      theta = zRandF(-zPI,zPI);
      sx = zRandF(-0.9,0.9);
      sy = zRandF(-0.9,0.9);
      expected = ZEO_INTERSECT_DEGENERATE;
      switch( k ){
      case 0: expected = ZEO_INTERSECT_SOLID; break;
      case 1: sx = 1; break;
      case 2: sx = 1; sy = -1; break;
      case 3: sx = 1 + zRandF(1.0e-3,1); expected = ZEO_INTERSECT_EMPTY; break;
      case 4: sx = 1 + zRandF(1.0e-3,1); sy = 1 + zRandF(1.0e-3,1); expected = ZEO_INTERSECT_EMPTY; break;
      case 5: sx = sy = 0; expected = ZEO_INTERSECT_SOLID; break;
      default: ;
      }
      square( v1, 0, 0, theta, offset, 1 );
      square( v2, sx, sy, theta, offset, 1 );
      for( j=0; j<4; j++ ){
        zVec2DMulDRC( &v1[j], scale );
        zVec2DMulDRC( &v2[j], scale );
      }
      if( i % 4 >= 2 ) reverse( v2, 4 );
      create_pg( &pg1, v1, 4 );
      create_pg( &pg2, v2, 4 );
      status = i % 3 ? zIntersectPG2DStatus( &pg1, &pg2, &pgcol ) : zIntersectPG2DStatus( &pg2, &pg1, &pgcol );
      if( status != expected ) result[k] = false;
      if( status == ZEO_INTERSECT_SOLID ){
        area = 0.5 * area2( zPG2DVertBuf(&pgcol), zPG2DVertNum(&pgcol) ) / ( scale * scale );
        if( !check_output( &pgcol ) ||
            fabs( area - ( 1 - fabs(sx) ) * ( 1 - fabs(sy) ) ) > 1.0e-12 * ( 1 + offset ) ) result[k] = false;
      } else
      if( zPG2DVertNum(&pgcol) != 0 || zPG2DFaceNum(&pgcol) != 0 ) result[k] = false;
      zPG2DDestroy( &pgcol );
      zPG2DDestroy( &pg1 );
      zPG2DDestroy( &pg2 );
    }
  }
  zAssert( zIntersectPG2DStatus (overlapping squares), result[0] );
  zAssert( zIntersectPG2DStatus (squares touching at an edge), result[1] );
  zAssert( zIntersectPG2DStatus (squares touching at a vertex), result[2] );
  zAssert( zIntersectPG2DStatus (separated squares), result[3] );
  zAssert( zIntersectPG2DStatus (separated squares along two axes), result[4] );
  zAssert( zIntersectPG2DStatus (identical squares), result[5] );
}

/* segments and points as inputs. */
void assert_intersect_pg2d_lower(void)
{
  zVec2D sq[4], seg[2], pt[1];
  zPG2D pgsq, pg, pgcol;
  bool result = true;

  square( sq, 0, 0, 0, 0, 1 );
  create_pg( &pgsq, sq, 4 );
  /* a segment across the square */
  zVec2DCreate( &seg[0], -1, 0.5 ); zVec2DCreate( &seg[1], 2, 0.5 );
  create_pg( &pg, seg, 2 );
  if( zIntersectPG2DStatus( &pgsq, &pg, &pgcol ) != ZEO_INTERSECT_DEGENERATE || zPG2DVertNum(&pgcol) != 0 ) result = false;
  if( zIntersectPG2DStatus( &pg, &pgsq, &pgcol ) != ZEO_INTERSECT_DEGENERATE ) result = false;
  if( zIntersectPG2D( &pgsq, &pg, &pgcol ) ) result = false;
  zPG2DDestroy( &pg );
  /* a segment apart from the square */
  zVec2DCreate( &seg[0], -1, 1.5 ); zVec2DCreate( &seg[1], 2, 1.5 );
  create_pg( &pg, seg, 2 );
  if( zIntersectPG2DStatus( &pgsq, &pg, &pgcol ) != ZEO_INTERSECT_EMPTY ) result = false;
  zPG2DDestroy( &pg );
  /* a collinear polygon across the square */
  zVec2DCreate( &sq[0], -1, -1 ); zVec2DCreate( &sq[1], 0.5, 0.5 ); zVec2DCreate( &sq[2], 2, 2 );
  create_pg( &pg, sq, 3 );
  if( zIntersectPG2DStatus( &pgsq, &pg, &pgcol ) != ZEO_INTERSECT_DEGENERATE ) result = false;
  zPG2DDestroy( &pg );
  /* a point inside and outside of the square */
  zVec2DCreate( &pt[0], 0.3, 0.6 );
  create_pg( &pg, pt, 1 );
  if( zIntersectPG2DStatus( &pgsq, &pg, &pgcol ) != ZEO_INTERSECT_DEGENERATE ) result = false;
  zVec2DCreate( zPG2DVert(&pg,0), 1.3, 0.6 );
  if( zIntersectPG2DStatus( &pgsq, &pg, &pgcol ) != ZEO_INTERSECT_EMPTY ) result = false;
  zPG2DDestroy( &pg );
  /* empty input */
  zPG2DInit( &pg );
  if( zIntersectPG2DStatus( &pgsq, &pg, &pgcol ) != ZEO_INTERSECT_EMPTY ) result = false;
  zPG2DDestroy( &pgsq );
  zAssert( zIntersectPG2DStatus (segments and points), result );
}

/* convex polygons with an almost duplicate vertex of various sizes and positions, the error of which is
 * about the rounding error. */
void assert_intersect_pg2d_duplicate(void)
{
  zVec2D v1[32], v2[32], vc[256];
  zPG2D pg1, pg2, pgcol;
  double offset[] = { 0, 1.0e3, 1.0e6 };
  double scale, a, d, theta;
  int i, j, k, n1, n2, nc;
  bool result = true;

  for( i=0; i<N*3; i++ ){
    scale = pow( 10, zRandF(-6,6) );
    n1 = random_convex( v1, 0, 0, 1 );
    n2 = random_convex( v2, zRandF(-0.5,0.5), zRandF(-0.5,0.5), 1 );
    nc = clip( v1, n1, v2, n2, vc );
    if( nc < 3 || ( a = area2( vc, nc ) ) < 0.1 ) continue;
    k = zRandI( 0, n1-1 );
    for( j=n1++; j>k; j-- ) zVec2DCopy( &v1[j-1], &v1[j] );
    d = zRandF( 0, 5.0e-13 );
    theta = zRandF( -zPI, zPI );
    v1[k].c.x += d * cos(theta);
    v1[k].c.y += d * sin(theta);
    for( j=0; j<n1; j++ ) zVec2DCreate( &v1[j], ( v1[j].c.x + offset[i%3] )*scale, ( v1[j].c.y - offset[i%3] )*scale );
    for( j=0; j<n2; j++ ) zVec2DCreate( &v2[j], ( v2[j].c.x + offset[i%3] )*scale, ( v2[j].c.y - offset[i%3] )*scale );
    create_pg( &pg1, v1, n1 );
    create_pg( &pg2, v2, n2 );
    if( zIntersectPG2DStatus( &pg1, &pg2, &pgcol ) != ZEO_INTERSECT_SOLID || !check_output( &pgcol ) ||
        fabs( area2( zPG2DVertBuf(&pgcol), zPG2DVertNum(&pgcol) )/(scale*scale) - a ) > 1.0e-7 ) result = false;
    zPG2DDestroy( &pg1 );
    zPG2DDestroy( &pg2 );
    zPG2DDestroy( &pgcol );
  }
  zAssert( zIntersectPG2DStatus (almost duplicate vertices), result );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_intersect_pg2d_status();
  assert_intersect_pg2d_random();
  assert_intersect_pg2d_lower();
  assert_intersect_pg2d_duplicate();
  return 0;
}
