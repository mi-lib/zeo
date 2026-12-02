#include <zeo/zeo_shape3d.h>

void output_header(FILE *fp)
{
  fprintf( fp, "[optic]\n" );
  fprintf( fp, "name: white\n" );
  fprintf( fp, "ambient: 0.8 0.8 0.8\n" );
  fprintf( fp, "diffuse: 1.0 1.0 1.0\n" );
  fprintf( fp, "specular: 0.0 0.0 0.0\n" );
  fprintf( fp, "opacity: 0.8\n" );
  fprintf( fp, "esr: 1.0\n\n" );
  fprintf( fp, "[optic]\n" );
  fprintf( fp, "name: red\n" );
  fprintf( fp, "ambient: 0.8 0.8 0.8\n" );
  fprintf( fp, "diffuse: 1.0 0.0 0.0\n" );
  fprintf( fp, "specular: 0.0 0.0 0.0\n" );
  fprintf( fp, "opacity: 1.0\n" );
  fprintf( fp, "esr: 1.0\n\n" );
  fprintf( fp, "[optic]\n" );
  fprintf( fp, "name: cyan\n" );
  fprintf( fp, "ambient: 0.8 0.8 0.8\n" );
  fprintf( fp, "diffuse: 0.4 1.0 1.0\n" );
  fprintf( fp, "specular: 0.0 0.0 0.0\n" );
  fprintf( fp, "opacity: 0.3\n" );
  fprintf( fp, "esr: 1.0\n\n" );
}

void output_cone(FILE *fp, zCone3D *cone)
{
  fprintf( fp, "[shape]\n" );
  fprintf( fp, "name: cone\n" );
  fprintf( fp, "type: cone\n" );
  fprintf( fp, "optic: cyan\n" );
  fprintf( fp, "center: " );
  zVec3DValueNLFPrint( fp, zCone3DCenter(cone) );
  fprintf( fp, "vert: " );
  zVec3DValueNLFPrint( fp, zCone3DVert(cone) );
  fprintf( fp, "radius: %g\n\n", zCone3DRadius(cone) );
}

void output_point_inside(FILE *fp, zVec3D *p, int i)
{
  fprintf( fp, "[shape]\n" );
  fprintf( fp, "name: point%d\n", i );
  fprintf( fp, "type: sphere\n" );
  fprintf( fp, "optic: red\n" );
  fprintf( fp, "center: " );
  zVec3DValueNLFPrint( fp, p );
  fprintf( fp, "radius: 0.1\n\n" );
}

void output_point_outside(FILE *fp, zVec3D *p, int i)
{
  fprintf( fp, "[shape]\n" );
  fprintf( fp, "name: point%d\n", i );
  fprintf( fp, "type: sphere\n" );
  fprintf( fp, "optic: white\n" );
  fprintf( fp, "center: " );
  zVec3DValueNLFPrint( fp, p );
  fprintf( fp, "radius: 0.05\n\n" );
}

#define N 1000
#define DEFAULT_MARGIN zTOL

int main(int argc, char *argv[])
{
  zVec3D c1, c2, v;
  zCone3D cone;
  double margin;
  int i;
  FILE *fp;

  zRandInit();
  fp = fopen( "result.ztk", "w" );
  output_header( fp );
  zVec3DCreate( &c1, 1, 1, -2 );
  zVec3DCreate( &c2,-1,-1, 2 );
  zCone3DCreate( &cone, &c1, &c2, 2, 0 );

  margin = argc > 1 ? atof( argv[1] ) : DEFAULT_MARGIN;
  for( i=0; i<N; i++ ){
    zVec3DCreate( &v, zRandF(-5,5), zRandF(-5,5), zRandF(-5,5) );
    if( zCone3DPointIsInside( &cone, &v, margin ) )
      output_point_inside( fp, &v, i );
#if 0
    else
      output_point_outside( fp, &v, i );
#endif
  }
  output_cone( fp, &cone );
  fclose( fp );
  return 0;
}
