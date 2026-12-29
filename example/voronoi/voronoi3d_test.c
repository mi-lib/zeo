#include <zeo/zeo.h>

#define N 30
#define RADIUS  0.2 /* radius of balls to show seeds */
#define OPACITY 0.4 /* opacity of cells */
#define SCALE   0.5 /* ratio of the displacement of a cell to the distance of the seed from the center */

void generate_points(zVec3DData *data, int n)
{
  zVec3D p;
  int i;

  zVec3DDataInitArray( data, n );
  for( i=0; i<n; i++ )
    zVec3DDataAdd( data, zVec3DCreate( &p, zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) ) );
}

/* allocate shapes and optical properties. */
bool alloc_multishape(zMultiShape3D *ms, int num_shape, int num_optic)
{
  zMultiShape3DInit( ms );
  zMultiShape3DAllocShapeArray( ms, num_shape );
  zMultiShape3DAllocOpticArray( ms, num_optic );
  if( zMultiShape3DShapeNum(ms) == num_shape && zMultiShape3DOpticNum(ms) == num_optic ) return true;
  zMultiShape3DDestroy( ms );
  return false;
}

/* displacement of a cell away from the center in proportion to the distance of the seed from it, which
 * makes gaps between cells without rotating nor scaling them. */
zVec3D *cell_shift(const zVoronoi3DCell *vc, const zVec3D *center, zVec3D *shift)
{
  zVec3DSub( vc->data.seed, center, shift );
  return zVec3DMulDRC( shift, SCALE );
}

/* output seeds as small balls, which are moved together with cells. */
bool output_seeds(zVoronoi3DList *vl, const zVec3D *center, const char filename[])
{
  zMultiShape3D ms;
  zShape3D *shape;
  zVoronoi3DCell *vc;
  zVec3D seed;
  char name[BUFSIZ];
  int i = 0;
  bool ret = false;

  if( !alloc_multishape( &ms, zListSize(vl), 1 ) ) return false;
  zOpticalInfoCreateSimple( zMultiShape3DOptic(&ms,0), 1.0, 0.2, 0.1, "red" );
  zListForEach( vl, vc ){
    shape = zMultiShape3DShape(&ms,i);
    cell_shift( vc, center, &seed );
    zVec3DAddDRC( &seed, vc->data.seed );
    if( !zShape3DSphereCreate( shape, &seed, RADIUS, 0 ) ) goto TERMINATE;
    sprintf( name, "seed%d", i );
    zNameSet( shape, name );
    zShape3DSetOptic( shape, zMultiShape3DOptic(&ms,0) );
    i++;
  }
  ret = zMultiShape3DWriteZTK( &ms, filename );
 TERMINATE:
  zMultiShape3DDestroy( &ms );
  return ret;
}

/* output cells as translucent polyhedra in different colors. */
bool output_cells(zVoronoi3DList *vl, const zVec3D *center, const char filename[])
{
  zMultiShape3D ms;
  zShape3D *shape;
  zOpticalInfo *optic;
  zVoronoi3DCell *vc;
  zVec3D shift;
  zHSV hsv;
  zRGB rgb;
  char name[BUFSIZ];
  int i = 0, j;
  bool ret = false;

  if( !alloc_multishape( &ms, zListSize(vl), zListSize(vl) ) ) return false;
  zListForEach( vl, vc ){
    shape = zMultiShape3DShape(&ms,i);
    optic = zMultiShape3DOptic(&ms,i);
    hsv.hue = 360.0 * i / zListSize(vl);
    hsv.sat = 0.6;
    hsv.val = 1.0;
    zHSV2RGB( &hsv, &rgb );
    sprintf( name, "color%d", i );
    zOpticalInfoCreateSimple( optic, rgb.r, rgb.g, rgb.b, name );
    zOpticalInfoSetOpacity( optic, OPACITY );
    if( !zShape3DQueryAssign( shape, "polyhedron" ) || !zPH3DClone( &vc->data.cell, zShape3DPH(shape) ) ) goto TERMINATE;
    cell_shift( vc, center, &shift );
    for( j=0; j<zShape3DVertNum(shape); j++ )
      zVec3DAddDRC( zShape3DVert(shape,j), &shift );
    sprintf( name, "cell%d", i );
    zNameSet( shape, name );
    zShape3DSetOptic( shape, optic );
    i++;
  }
  ret = zMultiShape3DWriteZTK( &ms, filename );
 TERMINATE:
  zMultiShape3DDestroy( &ms );
  return ret;
}

int main(int argc, char *argv[])
{
  zVec3DData data;
  zVoronoi3DList vl;
  zVec3D center;

  zRandInit();
  generate_points( &data, argc > 1 ? atoi( argv[1] ) : N );
  if( zVec3DDataVoronoiDiagram( &data, &vl ) ){
    printf( "%d points, %d cells\n", (int)zVec3DDataSize(&data), (int)zListSize(&vl) );
    zVec3DDataBarycenter( &data, &center );
    output_seeds( &vl, &center, "points.ztk" );
    output_cells( &vl, &center, "voronoi.ztk" );
  }
  zVoronoi3DListDestroy( &vl );
  zVec3DDataDestroy( &data );
  return 0;
}
