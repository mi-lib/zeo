/* find the bounding ellipsoid of points sampled from a random ellipsoid, and output the points and the
 * bounding ellipsoid to files. */
#include <zeo/zeo.h>

#define POINT_FILE     "boundingellipsoid.pcd"
#define ELLIPSOID_FILE "boundingellipsoid.ztk"

#define N 10000

/* a unit vector in a random direction */
zVec3D *create_dir(zVec3D *dir)
{
  double z, r, t;

  z = zRandF(-1,1);
  r = sqrt( 1 - z*z );
  t = zRandF(-zPI,zPI);
  return zVec3DCreate( dir, r*cos(t), r*sin(t), z );
}

/* a random ellipsoid, whose radii are in descending order */
void create_ellipsoid(zEllips3D *ellips)
{
  zVec3D center, aa;
  zMat3D att;

  zVec3DCreate( &center, zRandF(-1,1), zRandF(-1,1), zRandF(-1,1) );
  zVec3DMulDRC( create_dir( &aa ), zRandF(-zPI,zPI) );
  zMat3DFromAA( &att, &aa );
  zEllips3DCreate( ellips, &center, &att.v[0], &att.v[1], &att.v[2], zRandF(1,1.5), zRandF(0.6,1), zRandF(0.2,0.6), 0 );
}

/* sample points on the surface of an ellipsoid (the first half) and inside of it (the latter half). */
bool create_points(const zEllips3D *ellips, int n, zVec3DData *data)
{
  zVec3D p;
  int i, j;

  if( !zVec3DDataInitArray( data, n ) ) return false;
  for( i=0; i<n; i++ ){
    create_dir( &p );
    if( i >= n / 2 ) zVec3DMulDRC( &p, pow( zRandF(0,1), 1.0/3 ) );
    for( j=0; j<3; j++ ) p.e[j] *= zEllips3DRadius(ellips,j);
    zXform3DDRC( &ellips->f, &p );
    if( !zVec3DDataAdd( data, &p ) ) return false;
  }
  return true;
}

/* the maximum signed distance of the points from an ellipsoid, which is positive if a point is outside */
double max_dist(const zEllips3D *ellips, zVec3DData *data)
{
  zVec3D *p;
  double d, d_max = -HUGE_VAL;

  zVec3DDataRewind( data );
  while( ( p = zVec3DDataFetch( data ) ) )
    if( ( d = zEllips3DSignedDistFromPoint( ellips, p ) ) > d_max ) d_max = d;
  return d_max;
}

void print_ellipsoid(const char *name, const zEllips3D *ellips)
{
  printf( "%-9s: center = (%8.5f, %8.5f, %8.5f), radii = (%.5f, %.5f, %.5f), volume = %.5f\n", name,
    zEllips3DCenter(ellips)->c.x, zEllips3DCenter(ellips)->c.y, zEllips3DCenter(ellips)->c.z,
    zEllips3DRadiusX(ellips), zEllips3DRadiusY(ellips), zEllips3DRadiusZ(ellips), zEllips3DVolume(ellips) );
}

/* output a translucent ellipsoid. */
bool output_ellipsoid(const zEllips3D *ellips)
{
  FILE *fp;

  if( !( fp = fopen( ELLIPSOID_FILE, "w" ) ) ){
    ZOPENERROR( ELLIPSOID_FILE );
    return false;
  }
  fprintf( fp, "[zeo::optic]\nname: blue\nambient: 0.2, 0.4, 0.8\ndiffuse: 0.3, 0.6, 1.0\nopacity: 0.4\n\n" );
  fprintf( fp, "[zeo::shape]\nname: boundingellipsoid\ntype: ellipsoid\noptic: blue\n" );
  zEllips3DFPrintZTK( fp, ellips );
  fclose( fp );
  return true;
}

int main(int argc, char *argv[])
{
  zVec3DData data;
  zEllips3D ellips, be;
  int ret = 1;

  zRandInit();
  create_ellipsoid( &ellips );
  if( create_points( &ellips, N, &data ) && zVec3DDataBoundingEllips( &data, &be ) ){
    zEllips3DSetDiv( &be, 64 );
    print_ellipsoid( "original", &ellips );
    print_ellipsoid( "bounding", &be );
    printf( "maximum signed distance of points from the bounding ellipsoid = %g\n", max_dist( &be, &data ) );
    if( zVec3DDataWritePCDFile( &data, POINT_FILE, "ascii" ) && output_ellipsoid( &be ) ){
      printf( "To see the result, run: rk_view -auto %s %s\n", POINT_FILE, ELLIPSOID_FILE );
      ret = 0;
    }
  }
  zVec3DDataDestroy( &data );
  return ret;
}
