#include <zeo/zeo_shape3d.h>

void foutput(FILE *fp, zNURBS3D *nurbs, const char *shapename, const char *opticname, float rd, float gd, float bd)
{
  fprintf( fp, "[zeo::optic]\n" );
  fprintf( fp, "name: %s\n", opticname );
  fprintf( fp, "ambient: 0.5, 0.5, 0.5\n" );
  fprintf( fp, "diffuse: %g, %g, %g\n", rd, gd, bd );
  fprintf( fp, "[zeo::shape]\n" );
  fprintf( fp, "name: %s\n", shapename );
  fprintf( fp, "type: nurbs\n" );
  fprintf( fp, "optic: %s\n", opticname );
  zNURBS3DFPrintZTK( fp, nurbs );
}

int main(void)
{
  zNURBS3D nurbs;
  zBox3D box;
  zSphere3D sphere;
  zCyl3D cylinder;
  zCone3D cone;
  zEllips3D ellips;
  zECyl3D ecyl;
  zVec3D center1, center2;
  zVec3D ax, ay, az;
  FILE *fp;

  fp = fopen( "primitive.ztk", "w" );

  zVec3DCreate( &center1, 0, 0, 1.7 );
  zVec3DCreate( &az, 0, 0, 10 );
  zVec3DOrthonormalSpace( &az, &ax, &ay );
  zBox3DCreate( &box, &center1, &ax, &ay, &az, 0.8, 0.6, 0.5 );
  zBox3DToNURBS( &box, &nurbs );
  foutput( fp, &nurbs, "box", "white", 1.0, 1.0, 1.0 );
  zNURBS3DDestroy( &nurbs );

  zVec3DCreate( &center1, 0, 1, 1.5 );
  zSphere3DCreate( &sphere, &center1, 0.5, 0 );
  zSphere3DToNURBS( &sphere, &nurbs );
  foutput( fp, &nurbs, "sphere", "lightblue", 0.5, 0.5, 1.0 );
  zNURBS3DDestroy( &nurbs );

  zVec3DCreate( &center1, 0,-1, 0.9 );
  zVec3DCreate( &center2, 0,-1.2, 1.8 );
  zCyl3DCreate( &cylinder, &center1, &center2, 0.3, 0 );
  zCyl3DToNURBS( &cylinder, &nurbs );
  foutput( fp, &nurbs, "cylinder", "orange", 1.0, 0.5, 0.0 );
  zNURBS3DDestroy( &nurbs );

  zVec3DCreate( &center1, 0, 1, 0 );
  zVec3DCreate( &center2, 0, 1.8, 1.0 );
  zVec3DSub( &center2, &center1, &az );
  zVec3DOrthonormalSpace( &az, &ax, &ay );
  zECyl3DCreate( &ecyl, &center1, &center2, 0.2, 0.4, &ax, 0 );
  zECyl3DToNURBS( &ecyl, &nurbs );
  foutput( fp, &nurbs, "ellipticcylinder", "lightgreen", 0.5, 1.0, 0.5 );
  zNURBS3DDestroy( &nurbs );

  zVec3DCreate( &center1, 0, -1, 0 );
  zVec3DCreate( &center2, 0, -1.8, 1.0 );
  zCone3DCreate( &cone, &center1, &center2, 0.5, 0 );
  zCone3DToNURBS( &cone, &nurbs );
  foutput( fp, &nurbs, "cone", "lightcyan", 0.5, 1.0, 1.0 );
  zNURBS3DDestroy( &nurbs );

  zVec3DCreate( &center1, 0, 0, 0.2 );
  zVec3DCreate( &az, 1.0, 1.0, 0.2 );
  zVec3DOrthonormalSpace( &az, &ax, &ay );
  zEllips3DCreate( &ellips, &center1, &ax, &ay, &az, 0.5, 0.4, 0.6, 0 );
  zEllips3DToNURBS( &ellips, &nurbs );
  foutput( fp, &nurbs, "ellipsoid", "yellow", 1.0, 1.0, 0.0 );
  zNURBS3DDestroy( &nurbs );

  zVec3DCreate( &center1, 0, 0, 1 );
  zVec3DCreate( &az, 0, 0.1, 0.8 );
  zVec3DOrthonormalSpace( &az, &ax, &ay );
  zNURBS3DCreateTorus( &nurbs, &center1, &ax, &ay, &az, 0.5, 0.2 );
  foutput( fp, &nurbs, "torus", "red", 1.0, 0.0, 0.0 );
  zNURBS3DDestroy( &nurbs );

  fclose( fp );
  return 0;
}
