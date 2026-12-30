#include <zeo/zeo_shape3d.h>

#define SIZE     6
#define ORDER    3
#define CP_R     0.05
#define TOL      1.0e-10
#define TOL_FAIR 0.1

void create_surface(zNURBS3D *nurbs)
{
  int i, j;

  zNURBS3DAlloc( nurbs, SIZE, SIZE, ORDER, ORDER );
  zNURBS3DSetSlice( nurbs, 40, 40 );
  for( i=0; i<SIZE; i++ )
    for( j=0; j<SIZE; j++ )
      zVec3DCreate( zNURBS3DCP(nurbs,i,j), i, j, sin(1.5*i) * cos(1.2*j) );
}

/* output a surface and its control points as small spheres. */
bool output(const char *filename, const zNURBS3D *nurbs)
{
  FILE *fp;
  int i, j;

  if( !( fp = fopen( filename, "w" ) ) ){
    ZOPENERROR( filename );
    return false;
  }
  fprintf( fp, "[zeo::optic]\nname: lightblue\nambient: 0.25, 0.25, 0.5\ndiffuse: 0.5, 0.5, 1.0\n\n" );
  fprintf( fp, "[zeo::optic]\nname: red\nambient: 0.5, 0.0, 0.0\ndiffuse: 1.0, 0.0, 0.0\n\n" );
  fprintf( fp, "[zeo::shape]\nname: surface\ntype: nurbs\noptic: lightblue\n" );
  zNURBS3DFPrintZTK( fp, nurbs );
  for( i=0; i<zNURBS3DCPNum(nurbs,0); i++ )
    for( j=0; j<zNURBS3DCPNum(nurbs,1); j++ ){
      fprintf( fp, "\n[zeo::shape]\nname: cp_%d_%d\ntype: sphere\noptic: red\ncenter: ", i, j );
      zVec3DFPrint( fp, zNURBS3DCP(nurbs,i,j) );
      fprintf( fp, "radius: %g\n", CP_R );
    }
  fclose( fp );
  printf( "%s: %d x %d control points\n", filename, zNURBS3DCPNum(nurbs,0), zNURBS3DCPNum(nurbs,1) );
  return true;
}

/* insert a knot at the middle of each interval of knots. */
bool insert_knot(zNURBS3D *nurbs, int axis)
{
  int i;

  for( i=zNURBS3DCPNum(nurbs,axis); i>ORDER; i-- )
    if( zNURBS3DInsertKnot( nurbs, axis, 0.5 * ( zNURBS3DKnot(nurbs,axis,i-1) + zNURBS3DKnot(nurbs,axis,i) ) ) < 0 ) return false;
  return true;
}

/* delete as many knots as possible with a tolerance for each. */
void delete_knot(zNURBS3D *nurbs, int axis, double tol)
{
  int i;

  for( i=zNURBS3DCPNum(nurbs,axis)-1; i>ORDER; i-- )
    zNURBS3DDeleteKnot( nurbs, axis, i, tol );
}

int main(int argc, char *argv[])
{
  zNURBS3D nurbs;
  double tol;
  int axis;
  bool result;

  tol = argc > 1 ? atof( argv[1] ) : TOL_FAIR;
  create_surface( &nurbs );
  result = output( "original.ztk", &nurbs ) &&
    insert_knot( &nurbs, 0 ) && insert_knot( &nurbs, 1 ) && output( "inserted.ztk", &nurbs );
  if( result ){ /* only redundant knots */
    for( axis=0; axis<2; axis++ ) delete_knot( &nurbs, axis, TOL );
    result = output( "deleted.ztk", &nurbs );
  }
  if( result ){ /* the shape is slightly changed */
    for( axis=0; axis<2; axis++ ) delete_knot( &nurbs, axis, tol );
    result = output( "simplified.ztk", &nurbs );
  }
  zNURBS3DDestroy( &nurbs );
  return result ? 0 : 1;
}
