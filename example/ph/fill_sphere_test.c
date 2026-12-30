#include <zeo/zeo.h>

#define OPACITY 0.3 /* opacity of the original shape */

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

/* output the original shape, which is translucent. */
bool output_original(const zPH3D *ph, const char filename[])
{
  zMultiShape3D ms;
  zShape3D shape;
  zOpticalInfo oi;
  char name[] = "gray";
  bool ret;

  zMultiShape3DInit( &ms );
  zOpticalInfoCreateSimple( &oi, 0.8, 0.8, 0.8, name );
  zOpticalInfoSetOpacity( &oi, OPACITY );
  zShape3DInit( &shape );
  zNameSet( &shape, "original" );
  zShape3DSetOptic( &shape, &oi );
  ret = zShape3DQueryAssign( &shape, "polyhedron" ) && zPH3DClone( ph, zShape3DPH(&shape) ) &&
        zMultiShape3DAddShape( &ms, &shape ) && zMultiShape3DWriteZTK( &ms, filename );
  zShape3DDestroy( &shape );
  zOpticalInfoDestroy( &oi );
  zMultiShape3DDestroy( &ms );
  return ret;
}

/* output spheres. */
bool output_spheres(const zSphere3DList *list, const char filename[])
{
  zMultiShape3D ms;
  zShape3D shape;
  zSphere3DListCell *cp;
  zOpticalInfo oi;
  char name[BUFSIZ] = "orange";
  int i = 0;
  bool ret = true;

  zMultiShape3DInit( &ms );
  zOpticalInfoCreateSimple( &oi, 1.0, 0.6, 0.2, name );
  zListForEach( list, cp ){
    sprintf( name, "sphere%d", i++ );
    zShape3DSphereCreate( &shape, zSphere3DCenter(&cp->data), zSphere3DRadius(&cp->data), zSphere3DDiv(&cp->data) );
    zNameSet( &shape, name );
    zShape3DSetOptic( &shape, &oi );
    ret = zMultiShape3DAddShape( &ms, &shape ) != NULL;
    zShape3DDestroy( &shape );
    if( !ret ) break;
  }
  ret = ret && zMultiShape3DWriteZTK( &ms, filename );
  zOpticalInfoDestroy( &oi );
  zMultiShape3DDestroy( &ms );
  return ret;
}

/* usage: fill_sphere_test [L|cross|star|torus] [fill ratio] [tolerance] */
int main(int argc, char *argv[])
{
  zPH3D ph;
  zSphere3DList list;
  const char *name;
  double fillratio, tol;

  name = argc > 1 ? argv[1] : "cross";
  fillratio = argc > 2 ? atof( argv[2] ) : ZEO_FILL_SPHERE_RATIO_DEFAULT;
  tol = argc > 3 ? atof( argv[3] ) : ZEO_FILL_SPHERE_TOL_DEFAULT;
  if( !create_shape( &ph, name ) ){
    eprintf( "Usage: %s [L|cross|star|torus] [fill ratio] [tolerance]\n", argv[0] );
    return EXIT_FAILURE;
  }
  output_original( &ph, "original.ztk" );
  if( zPH3DFillSphere( &ph, fillratio, tol, &list ) > 0 ){
    printf( "%s: %d faces, fill ratio %g, tolerance %g, %d spheres\n", name, zPH3DFaceNum(&ph), fillratio, tol, (int)zListSize(&list) );
    output_spheres( &list, "spheres.ztk" );
  }
  zSphere3DListDestroy( &list );
  zPH3DDestroy( &ph );
  return EXIT_SUCCESS;
}
