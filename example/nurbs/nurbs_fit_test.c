/* fit a NURBS surface to noisy points on a grid, and output the points and the surface to files. */
#include <zeo/zeo.h>

#define POINT_FILE   "nurbs_fit.pcd"
#define SURFACE_FILE "nurbs_fit.ztk"

#define NU 61
#define NV 41

/* a wavy sheet */
zVec3D *sheet(double u, double v, zVec3D *p)
{
  return zVec3DCreate( p, 0.3*sin(zPIx2*u)*cos(zPIx2*v), 2*u-1, 1.5*v-0.75 );
}

/* a vase, which is closed along u */
zVec3D *vase(double u, double v, zVec3D *p)
{
  double r;

  r = 0.5 + 0.2 * sin(zPIx2*v);
  return zVec3DCreate( p, r*cos(zPIx2*u), r*sin(zPIx2*u), 2*v-1 );
}

/* a torus, which is closed along u and v */
zVec3D *torus(double u, double v, zVec3D *p)
{
  double r;

  r = 0.7 + 0.3 * cos(zPIx2*v);
  return zVec3DCreate( p, 0.3*sin(zPIx2*v), r*cos(zPIx2*u), r*sin(zPIx2*u) );
}

struct{
  const char *name;
  zVec3D *(* func)(double,double,zVec3D*);
  int flag;
} surface[] = {
  { "sheet", sheet, 0 },
  { "vase",  vase,  ZEO_NURBS3D_FIT_CLOSE_U },
  { "torus", torus, ZEO_NURBS3D_FIT_CLOSE_U | ZEO_NURBS3D_FIT_CLOSE_V },
  { NULL, NULL, 0 },
};

/* create points on a NU x NV grid with noise. The first row / column is repeated at the last on a closed surface. */
void create_points(zVec3D *(* func)(double,double,zVec3D*), int flag, double noise, zVec3DArray *point)
{
  zVec3D *p, d;
  int i, j;

  zVec3DArrayAlloc( point, NU*NV );
  for( i=0; i<NU; i++ )
    for( j=0; j<NV; j++ ){
      p = zArrayElem(point,i*NV+j);
      if( i == NU-1 && ( flag & ZEO_NURBS3D_FIT_CLOSE_U ) )
        zVec3DCopy( zArrayElem(point,j), p );
      else
      if( j == NV-1 && ( flag & ZEO_NURBS3D_FIT_CLOSE_V ) )
        zVec3DCopy( zArrayElem(point,i*NV), p );
      else{
        func( (double)i/(NU-1), (double)j/(NV-1), p );
        zVec3DCreate( &d, zRandF(-noise,noise), zRandF(-noise,noise), zRandF(-noise,noise) );
        zVec3DAddDRC( p, &d );
      }
    }
}

/* root mean square error */
double fit_error(const zNURBS3D *nurbs, const zVec3DArray *point, const zVec2DArray *param)
{
  zVec3D p;
  double e = 0;
  int i;

  for( i=0; i<zArraySize(point); i++ ){
    zNURBS3DVec( nurbs, zArrayElem(param,i)->c.x, zArrayElem(param,i)->c.y, &p );
    e += zVec3DSqrDist( &p, zArrayElem(point,i) );
  }
  return sqrt( e / zArraySize(point) );
}

bool output_points(const zVec3DArray *point)
{
  zVec3DData data;
  int i;
  bool ret;

  zVec3DDataInitList( &data );
  for( i=0; i<zArraySize(point); i++ )
    zVec3DDataAdd( &data, zArrayElem(point,i) );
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
  zVec3DArray point;
  zVec2DArray param;
  double noise;
  int id = 0, flag, ret;

  if( argc > 1 )
    for( id=0; surface[id].name && strcmp( surface[id].name, argv[1] ) != 0; id++ );
  if( !surface[id].name ){
    eprintf( "Usage: %s [sheet|vase|torus] [noise] [flag]\n", argv[0] );
    eprintf( "flag: sum of %d (weights), %d (parameters) and %d (knots, only for sheet)\n", ZM_NURBS_FIT_WEIGHT, ZM_NURBS_FIT_PARAM, ZM_NURBS_FIT_KNOT );
    return 1;
  }
  noise = argc > 2 ? atof( argv[2] ) : 0.01;
  flag = surface[id].flag | ( argc > 3 ? atoi( argv[3] ) & ZM_NURBS_FIT_ALL : 0 );

  zRandInit();
  create_points( surface[id].func, surface[id].flag, noise, &point );
  zVec2DArrayAlloc( &param, zArraySize(&point) );
  zNURBS3DAlloc( &nurbs, 14, 12, 3, 3 );
  zNURBS3DSetSlice( &nurbs, 60, 40 );
  zNURBS3DChordLengthParam( &nurbs, &point, NU, NV, &param );
  if( ( ret = zNURBS3DFit( &nurbs, &point, &param, flag, 0, 0 ) ) >= 0 ){
    printf( "number of iterations = %d\n", ret );
    printf( "root mean square error = %g\n", fit_error( &nurbs, &point, &param ) );
    if( output_points( &point ) && output_surface( &nurbs, surface[id].name ) )
      printf( "To see the result, run: rk_view -auto %s %s\n", POINT_FILE, SURFACE_FILE );
  }
  zNURBS3DDestroy( &nurbs );
  zVec3DArrayFree( &point );
  zVec2DArrayFree( &param );
  return ret < 0 ? 1 : 0;
}
