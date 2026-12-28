/* fit a NURBS surface to noisy points scattered on a closed or open surface, and output the points and the surface to files. */
#include <zeo/zeo.h>

#define POINT_FILE   "nurbs_fit_scatter.pcd"
#define SURFACE_FILE "nurbs_fit_scatter.ztk"

#define N 1500

/* a direction at random */
zVec3D *direction(zVec3D *p)
{
  double z, r, th;

  z = zRandF(-1,1);
  r = sqrt( 1 - z*z );
  th = zRandF(-zPI,zPI);
  return zVec3DCreate( p, r*cos(th), r*sin(th), z );
}

/* a smooth distorted ball */
zVec3D *blob(zVec3D *p)
{
  direction( p );
  zVec3DMulDRC( p, 1 + 0.6*p->c.x*p->c.y + 0.15*p->c.z );
  p->c.z *= 1.4;
  return p;
}

/* a peanut */
zVec3D *peanut(zVec3D *p)
{
  direction( p );
  return zVec3DMulDRC( p, 0.35 + 0.65*zSqr(p->c.z) );
}

/* a box, on each pair of faces of which the number of points is proportional to the area */
zVec3D *box(zVec3D *p)
{
  const double half[] = { 1, 0.7, 0.5 };
  double s;
  int i;

  s = zRandF( 0, half[1]*half[2] + half[2]*half[0] + half[0]*half[1] );
  for( i=0; i<2 && ( s -= half[(i+1)%3]*half[(i+2)%3] ) > 0; i++ );
  zVec3DCreate( p, zRandF(-1,1)*half[0], zRandF(-1,1)*half[1], zRandF(-1,1)*half[2] );
  p->e[i] = zRandF(-1,1) < 0 ? -half[i] : half[i];
  return p;
}

/* a cylinder */
zVec3D *cylinder(zVec3D *p)
{
  const double radius = 0.5, half = 1;
  double r, th;

  th = zRandF(-zPI,zPI);
  if( zRandF( 0, 2*half + radius ) < 2*half )
    return zVec3DCreate( p, radius*cos(th), radius*sin(th), zRandF(-half,half) );
  r = radius * sqrt( zRandF(0,1) );
  return zVec3DCreate( p, r*cos(th), r*sin(th), zRandF(-1,1) < 0 ? -half : half );
}

/* a wavy sheet */
zVec3D *sheet(zVec3D *p)
{
  zVec3DCreate( p, zRandF(-1,1), zRandF(-0.75,0.75), 0 );
  p->c.z = 0.3 * sin(zPI*p->c.x) * cos(zPIx2*p->c.y/1.5);
  return p;
}

/* a bowl, namely, a sphere without a cap */
zVec3D *bowl(zVec3D *p)
{
  do{
    direction( p );
  } while( p->c.z > 0.5 );
  return p;
}

struct{
  const char *name;
  zVec3D *(* func)(zVec3D*);
  bool closed;
  int flag;
} surface[] = {
  { "blob",     blob,     true,  0 },
  { "peanut",   peanut,   true,  0 },
  { "box",      box,      true,  ZM_NURBS_FIT_KNOT }, /* with ridges */
  { "cylinder", cylinder, true,  ZM_NURBS_FIT_KNOT },
  { "sheet",    sheet,    false, 0 },
  { "bowl",     bowl,     false, 0 },
  { NULL, NULL, false, 0 },
};

void create_points(zVec3D *(* func)(zVec3D*), double noise, zVec3DArray *point)
{
  zVec3D d;
  int i;

  zVec3DArrayAlloc( point, N );
  for( i=0; i<zArraySize(point); i++ ){
    func( zArrayElem(point,i) );
    zVec3DCreate( &d, zRandF(-noise,noise), zRandF(-noise,noise), zRandF(-noise,noise) );
    zVec3DAddDRC( zArrayElem(point,i), &d );
  }
}

/* root mean square distance from the points to the surface */
double fit_error(const zNURBS3D *nurbs, const zVec3DArray *point)
{
  double e = 0;
  int i;

  for( i=0; i<zArraySize(point); i++ )
    e += zSqr( zNURBS3DDistFromPoint( nurbs, zArrayElem(point,i) ) );
  return sqrt( e / zArraySize(point) );
}

bool output_points(const zVec3DArray *point)
{
  zVec3DData data;
  bool ret;

  zVec3DDataAssignArray( &data, point );
  ret = zVec3DDataWritePCDFile( &data, POINT_FILE, "ascii" );
  zVec3DDataDestroy( &data );
  return ret;
}

bool output_surface(const zNURBS3D *nurbs, const char *name)
{
  FILE *fp;

  if( !( fp = fopen( SURFACE_FILE, "w" ) ) ){
    ZOPENERROR( SURFACE_FILE );
    return false;
  }
  fprintf( fp, "[zeo::optic]\nname: blue\nambient: 0.1, 0.2, 0.5\ndiffuse: 0.1, 0.3, 0.8\n\n" );
  fprintf( fp, "[zeo::shape]\nname: %s\ntype: nurbs\noptic: blue\n", name );
  zNURBS3DFPrintZTK( fp, nurbs );
  fclose( fp );
  return true;
}

int main(int argc, char *argv[])
{
  zNURBS3D nurbs;
  zNURBS3DFitter fitter;
  zVec3DArray point;
  double noise;
  int id = 0, ret;

  if( argc > 1 )
    for( id=0; surface[id].name && strcmp( surface[id].name, argv[1] ) != 0; id++ );
  if( !surface[id].name ){
    eprintf( "Usage: %s [blob|peanut|box|cylinder|sheet|bowl] [noise] [regularization coefficient]\n", argv[0] );
    return 1;
  }
  noise = argc > 2 ? atof( argv[2] ) : 0.01;

  zRandInit();
  create_points( surface[id].func, noise, &point );
  zNURBS3DAlloc( &nurbs, 14, 12, 3, 3 );
  zNURBS3DSetSlice( &nurbs, 60, 40 );
  if( argc > 3 ){ /* adjust the regularization coefficient */
    zNURBS3DFitterInit( &fitter );
    zNURBS3DFitterSetFlag( &fitter, surface[id].flag );
    zNURBS3DFitterSetRegCoeff( &fitter, atof( argv[3] ) );
    ret = surface[id].closed ? zNURBS3DFitterSolveClosed( &fitter, &nurbs, &point ) : zNURBS3DFitterSolveOpen( &fitter, &nurbs, &point );
  } else
    ret = surface[id].closed ? zNURBS3DFitClosed( &nurbs, &point, surface[id].flag, 0, 0 ) : zNURBS3DFitOpen( &nurbs, &point, surface[id].flag, 0, 0 );
  if( ret >= 0 ){
    printf( "number of iterations = %d\n", ret );
    printf( "root mean square error = %g\n", fit_error( &nurbs, &point ) );
    if( output_points( &point ) && output_surface( &nurbs, surface[id].name ) )
      printf( "To see the result, run: rk_view -auto %s %s\n", POINT_FILE, SURFACE_FILE );
  }
  zNURBS3DDestroy( &nurbs );
  zVec3DArrayFree( &point );
  return ret < 0 ? 1 : 0;
}
