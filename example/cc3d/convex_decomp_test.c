#include <zeo/zeo.h>

#define SCALE 0.3 /* ratio of the displacement of a part to the distance of it from the center */

/* a cube penetrated by two bars, which has a hole through it */
bool create_shape(zPH3D *ph)
{
  const double size[][3] = { { 4, 1, 1 }, { 1, 4, 1 }, { 2, 2, 2 } };
  zVec3D bottom[8], shift;
  zCC3D cc;
  zAABox3D universe;
  zPH3D prism;
  int i, j;
  bool ret;

  zVec3DCreate( &universe.min, -5, -5, -5 );
  zVec3DCreate( &universe.max,  5,  5,  5 );
  if( !zCC3DCreate( &cc, &universe ) ) return false;
  for( i=0; i<3; i++ ){
    for( j=0; j<4; j++ )
      zVec3DCreate( &bottom[j], ( j==1||j==2 ? 1 : -1 )*size[i][0], ( j>=2 ? 1 : -1 )*size[i][1], -size[i][2] );
    zVec3DCreate( &shift, 0, 0, 2*size[i][2] );
    zPH3DCreatePrism( &prism, bottom, 4, &shift );
    zCC3DMergeConvex( &cc, &prism );
    zPH3DDestroy( &prism );
  }
  for( j=0; j<8; j++ )
    zVec3DCreate( &bottom[j], 0.7*cos(zPIx2*j/8), 0.7*sin(zPIx2*j/8), -3 );
  zVec3DCreate( &shift, 0, 0, 6 );
  zPH3DCreatePrism( &prism, bottom, 8, &shift );
  zCC3DSubtractConvex( &cc, &prism );
  zPH3DDestroy( &prism );
  ret = zCC3DToPH3D( &cc, ph ) != NULL;
  zCC3DDestroy( &cc );
  return ret;
}

/* output convex parts in different colors, which are moved away from the center to make gaps. */
bool output_parts(zPH3DList *list, const zVec3D *center, const char filename[])
{
  zMultiShape3D ms;
  zShape3D *shape;
  zPH3DListCell *cp;
  zVec3D shift;
  zHSV hsv;
  zRGB rgb;
  char name[BUFSIZ];
  int i = 0, j;
  bool ret = false;

  zMultiShape3DInit( &ms );
  zMultiShape3DAllocShapeArray( &ms, zListSize(list) );
  zMultiShape3DAllocOpticArray( &ms, zListSize(list) );
  if( zMultiShape3DShapeNum(&ms) != zListSize(list) || zMultiShape3DOpticNum(&ms) != zListSize(list) ) goto TERMINATE;
  zListForEach( list, cp ){
    shape = zMultiShape3DShape(&ms,i);
    hsv.hue = 360.0 * i / zListSize(list);
    hsv.sat = 0.6;
    hsv.val = 1.0;
    zHSV2RGB( &hsv, &rgb );
    sprintf( name, "color%d", i );
    zOpticalInfoCreateSimple( zMultiShape3DOptic(&ms,i), rgb.r, rgb.g, rgb.b, name );
    if( !zShape3DQueryAssign( shape, "polyhedron" ) || !zPH3DClone( &cp->data, zShape3DPH(shape) ) ) goto TERMINATE;
    zPH3DBarycenter( &cp->data, &shift );
    zVec3DSubDRC( &shift, center );
    zVec3DMulDRC( &shift, SCALE );
    for( j=0; j<zShape3DVertNum(shape); j++ )
      zVec3DAddDRC( zShape3DVert(shape,j), &shift );
    sprintf( name, "part%d", i );
    zNameSet( shape, name );
    zShape3DSetOptic( shape, zMultiShape3DOptic(&ms,i) );
    i++;
  }
  ret = zMultiShape3DWriteZTK( &ms, filename );
 TERMINATE:
  zMultiShape3DDestroy( &ms );
  return ret;
}

/* usage: convex_decomp_test [PLY file] */
int main(int argc, char *argv[])
{
  zPH3D ph;
  zPH3DList list;
  zVec3D center;

  if( argc > 1 ){
    if( !zPH3DReadFilePLY( &ph, argv[1] ) || !zPH3DMergeVertDRC( &ph, 0 ) ) return EXIT_FAILURE;
  } else
    if( !create_shape( &ph ) ) return EXIT_FAILURE;
  if( zPH3DConvexDecomp( &ph, &list ) ){
    printf( "%d faces, %d convex parts\n", zPH3DFaceNum(&ph), (int)zListSize(&list) );
    zPH3DBarycenter( &ph, &center );
    output_parts( &list, &center, "parts.ztk" );
  }
  zPH3DListDestroy( &list );
  zPH3DDestroy( &ph );
  return EXIT_SUCCESS;
}
