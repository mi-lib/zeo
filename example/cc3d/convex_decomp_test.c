#include <zeo/zeo.h>

#define SCALE   0.3 /* ratio of the displacement of a part to the distance of it from the center */
#define OPACITY 0.5 /* opacity of convex parts */

/* an L-shaped prism */
bool create_lshape(zPH3D *ph)
{
  const double xy[][2] = { { 0, 0 }, { 2, 0 }, { 2, 1 }, { 1, 1 }, { 1, 3 }, { 0, 3 } };
  zVec3D bottom[6], shift;
  int i;

  for( i=0; i<6; i++ ) zVec3DCreate( &bottom[i], xy[i][0], xy[i][1], 0 );
  zVec3DCreate( &shift, 0, 0, 1 );
  return zPH3DCreatePrism( ph, bottom, 6, &shift ) != NULL;
}

/* a cube penetrated by two bars, which has a hole through it */
bool create_cross(zPH3D *ph)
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

/* a stellated octahedron, namely, the union of two tetrahedra. Vertices are the corners of a cube and the
 * centers of its faces. */
bool create_star(zPH3D *ph)
{
  zVec3D *v[3];
  int i, j, k, sign;

  if( !zPH3DAlloc( ph, 14, 24 ) ) return false;
  for( i=0; i<8; i++ ) /* corners */
    zVec3DCreate( zPH3DVert(ph,i), i & 1 ? 1 : -1, i & 2 ? 1 : -1, i & 4 ? 1 : -1 );
  for( i=0; i<6; i++ ){ /* centers of faces */
    zVec3DZero( zPH3DVert(ph,8+i) );
    zPH3DVert(ph,8+i)->e[i/2] = i % 2 ? 1 : -1;
  }
  for( i=0; i<8; i++ ){
    sign = 1;
    for( j=0; j<3; j++ ){
      v[j] = zPH3DVert( ph, 8 + 2*j + ( i >> j & 1 ) );
      if( !( i >> j & 1 ) ) sign = -sign;
    }
    for( j=0; j<3; j++ ){ /* faces around a corner, which are oriented outward */
      k = ( j + 1 ) % 3;
      if( sign > 0 )
        zTri3DCreate( zPH3DFace(ph,3*i+j), zPH3DVert(ph,i), v[j], v[k] );
      else
        zTri3DCreate( zPH3DFace(ph,3*i+j), zPH3DVert(ph,i), v[k], v[j] );
    }
  }
  return true;
}

/* a torus divided into 12 segments */
bool create_torus(zPH3D *ph)
{
  zVec3D loop[12], center, axis;
  int i;

  for( i=0; i<12; i++ )
    zVec3DCreate( &loop[i], 3 + cos(zPIx2*i/12), 0, sin(zPIx2*i/12) );
  zVec3DZero( &center );
  zVec3DCreate( &axis, 0, 0, 1 );
  return zPH3DCreateTorus( ph, loop, 12, 12, &center, &axis ) != NULL;
}

/* create a shape specified by its name. */
bool create_shape(zPH3D *ph, const char *name)
{
  const struct{
    const char *name;
    bool (*create)(zPH3D*);
  } shape[] = {
    { "L", create_lshape }, { "cross", create_cross }, { "star", create_star }, { "torus", create_torus },
  };
  int i;

  for( i=0; i<4; i++ )
    if( strcmp( name, shape[i].name ) == 0 ){
      if( !shape[i].create( ph ) ) return false;
      if( zPH3DVolume( ph ) < 0 ) zPH3DFlipDRC( ph );
      return true;
    }
  eprintf( "unknown shape: %s\n", name );
  return false;
}

/* output the original shape. */
bool output_original(const zPH3D *ph, const char filename[])
{
  zMultiShape3D ms;
  zShape3D *shape;
  char name[] = "gray";
  bool ret = false;

  zMultiShape3DInit( &ms );
  zMultiShape3DAllocShapeArray( &ms, 1 );
  zMultiShape3DAllocOpticArray( &ms, 1 );
  if( zMultiShape3DShapeNum(&ms) != 1 || zMultiShape3DOpticNum(&ms) != 1 ) goto TERMINATE;
  shape = zMultiShape3DShape(&ms,0);
  zOpticalInfoCreateSimple( zMultiShape3DOptic(&ms,0), 0.8, 0.8, 0.8, name );
  if( !zShape3DQueryAssign( shape, "polyhedron" ) || !zPH3DClone( ph, zShape3DPH(shape) ) ) goto TERMINATE;
  zNameSet( shape, "original" );
  zShape3DSetOptic( shape, zMultiShape3DOptic(&ms,0) );
  ret = zMultiShape3DWriteZTK( &ms, filename );
 TERMINATE:
  zMultiShape3DDestroy( &ms );
  return ret;
}

/* output translucent convex parts in different colors, which are moved away from the center to make gaps. */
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
    zOpticalInfoSetOpacity( zMultiShape3DOptic(&ms,i), OPACITY );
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

/* usage: convex_decomp_test [L|cross|star|torus] [tolerance] */
int main(int argc, char *argv[])
{
  zPH3D ph;
  zPH3DList list;
  zVec3D center;
  const char *name;
  double tol;

  name = argc > 1 ? argv[1] : "cross";
  tol = argc > 2 ? atof( argv[2] ) : ZEO_CONVEX_DECOMP_TOL_DEFAULT;
  if( !create_shape( &ph, name ) ){
    eprintf( "Usage: %s [L|cross|star|torus] [tolerance]\n", argv[0] );
    return EXIT_FAILURE;
  }
  output_original( &ph, "original.ztk" );
  if( zPH3DConvexDecomp( &ph, &list, tol ) ){
    printf( "%s: %d faces, tolerance %g, %d convex parts\n", name, zPH3DFaceNum(&ph), tol, (int)zListSize(&list) );
    zPH3DBarycenter( &ph, &center );
    output_parts( &list, &center, "parts.ztk" );
  }
  zPH3DListDestroy( &list );
  zPH3DDestroy( &ph );
  return EXIT_SUCCESS;
}
