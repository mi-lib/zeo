#include <zeo/zeo.h>

#define N 30
#define RADIUS  0.2 /* radius of balls to show points */
#define OPACITY 0.3 /* opacity of tetrahedra */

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

/* output points as small balls. */
bool output_points(zVec3DData *data, const char filename[])
{
  zMultiShape3D ms;
  zShape3D *shape;
  zVec3D *v;
  char name[BUFSIZ];
  int i;
  bool ret;

  if( !alloc_multishape( &ms, zVec3DDataSize(data), 1 ) ) return false;
  zOpticalInfoCreateSimple( zMultiShape3DOptic(&ms,0), 1.0, 0.3, 0.2, "red" );
  zVec3DDataRewind( data );
  for( i=0; ( v = zVec3DDataFetch( data ) ); i++ ){
    shape = zMultiShape3DShape(&ms,i);
    zShape3DSphereCreate( shape, v, RADIUS, 0 );
    sprintf( name, "point%d", i );
    zNameSet( shape, name );
    zShape3DSetOptic( shape, zMultiShape3DOptic(&ms,0) );
  }
  ret = zMultiShape3DWriteZTK( &ms, filename );
  zMultiShape3DDestroy( &ms );
  return ret;
}

/* create a polyhedron from a tetrahedron. */
bool create_tetra(zShape3D *shape, const zTetra3D *tetra)
{
  const int face[4][3] = { { 1, 2, 3 }, { 0, 3, 2 }, { 0, 1, 3 }, { 0, 2, 1 } };
  zPH3D *ph;
  int i;

  if( !zShape3DPHAlloc( shape, 4, 4 ) ) return false;
  ph = zShape3DPH(shape);
  for( i=0; i<4; i++ )
    zVec3DCopy( zTetra3DVert(tetra,i), zPH3DVert(ph,i) );
  for( i=0; i<4; i++ )
    zTri3DCreate( zPH3DFace(ph,i), zPH3DVert(ph,face[i][0]), zPH3DVert(ph,face[i][1]), zPH3DVert(ph,face[i][2]) );
  return true;
}

/* output tetrahedra as translucent polyhedra in different colors. */
bool output_tetra(zDelaunayTetra3DList *tl, const char filename[])
{
  zMultiShape3D ms;
  zShape3D *shape;
  zOpticalInfo *optic;
  zDelaunayTetra3DListCell *tc;
  zHSV hsv;
  zRGB rgb;
  char name[BUFSIZ];
  int i = 0;
  bool ret = false;

  if( !alloc_multishape( &ms, zListSize(tl), zListSize(tl) ) ) return false;
  zListForEach( tl, tc ){
    shape = zMultiShape3DShape(&ms,i);
    optic = zMultiShape3DOptic(&ms,i);
    hsv.hue = 360.0 * i / zListSize(tl);
    hsv.sat = 0.6;
    hsv.val = 1.0;
    zHSV2RGB( &hsv, &rgb );
    sprintf( name, "color%d", i );
    zOpticalInfoCreateSimple( optic, rgb.r, rgb.g, rgb.b, name );
    zOpticalInfoSetOpacity( optic, OPACITY );
    if( !create_tetra( shape, &tc->data.t ) ) goto TERMINATE;
    sprintf( name, "tetra%d", i );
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
  zDelaunayTetra3DList tl;

  zRandInit();
  generate_points( &data, argc > 1 ? atoi( argv[1] ) : N );
  output_points( &data, "points.ztk" );
  if( zVec3DDataDelaunayTetrahedralize( &data, &tl ) ){
    printf( "%d points, %d tetrahedra\n", (int)zVec3DDataSize(&data), (int)zListSize(&tl) );
    output_tetra( &tl, "tetra.ztk" );
  }
  zDelaunayTetra3DListDestroy( &tl );
  zVec3DDataDestroy( &data );
  return 0;
}
