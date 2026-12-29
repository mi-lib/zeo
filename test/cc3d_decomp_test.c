#include <zeo/zeo.h>

#define TOL 1.0e-9

#ifdef __cplusplus
#define _vec3D_(x,y,z) { x, y, z }
#else
#define _vec3D_(x,y,z) { { x, y, z } }
#endif /* __cplusplus */

/* merge a box to a cell complex. */
void merge_box(zCC3D *cc, double x0, double y0, double z0, double x1, double y1, double z1)
{
  zVec3D bottom[4], shift;
  zPH3D ph;

  zVec3DCreate( &bottom[0], x0, y0, z0 );
  zVec3DCreate( &bottom[1], x1, y0, z0 );
  zVec3DCreate( &bottom[2], x1, y1, z0 );
  zVec3DCreate( &bottom[3], x0, y1, z0 );
  zVec3DCreate( &shift, 0, 0, z1-z0 );
  zPH3DCreatePrism( &ph, bottom, 4, &shift );
  if( zPH3DVolume( &ph ) < 0 ) zPH3DFlipDRC( &ph );
  zCC3DMergeConvex( cc, &ph );
  zPH3DDestroy( &ph );
}

/* create a polyhedron as the union of boxes. */
void create_boxes(zPH3D *ph, const double box[][6], int n)
{
  zCC3D cc;
  zAABox3D universe;
  int i;

  zVec3DCreate( &universe.min, 0, 0, 0 );
  zVec3DCreate( &universe.max, 1, 1, 1 );
  zCC3DCreate( &cc, &universe );
  for( i=0; i<n; i++ )
    merge_box( &cc, box[i][0], box[i][1], box[i][2], box[i][3], box[i][4], box[i][5] );
  zCC3DToPH3D( &cc, ph );
  zCC3DDestroy( &cc );
}

/* transform a polyhedron at random. */
void xform_rand(zPH3D *ph)
{
  zFrame3D frame;
  zPH3D src;
  double scale;

  zVec3DCreate( zFrame3DPos(&frame), zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
  zMat3DFromZYX( zFrame3DAtt(&frame), zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
  scale = pow( 10, zRandF(-3,3) );
  zVec3DMulDRC( zFrame3DPos(&frame), scale );
  zPH3DScaleDRC( ph, scale );
  zPH3DClone( ph, &src );
  zPH3DXform( &src, &frame, ph );
  zPH3DDestroy( &src );
}

/* check if points in a polyhedron are inside of only one of parts, and the others are not of any. */
bool check_point(const zPH3D *ph, zPH3DList *list, int n)
{
  zPH3DListCell *cp;
  zAABox3D box;
  zVec3D p;
  double margin;
  int i, j, count, count_near;

  zPH3DAABB( ph, &box );
  margin = TOL * zVec3DDist( &box.min, &box.max );
  for( i=0; i<n; i++ ){
    for( j=0; j<3; j++ ) p.e[j] = zRandF( box.min.e[j], box.max.e[j] );
    count = count_near = 0;
    zListForEach( list, cp ){
      if( zPH3DPointIsInside( &cp->data, &p,-margin ) ) count++;
      if( zPH3DPointIsInside( &cp->data, &p, margin ) ) count_near++;
    }
    if( count > 1 ) return false;
    if( zPH3DPointIsInside( ph, &p,-margin ) && count_near == 0 ) return false;
    if( !zPH3DPointIsInside( ph, &p, margin ) && count > 0 ) return false;
  }
  return true;
}

/* decompose a polyhedron, and check if the parts are convex and exactly fill it. It returns the number of
 * the parts, or -1 if the result is invalid. */
int decomp(const zPH3D *ph)
{
  zPH3DList list;
  zPH3DListCell *cp;
  double vol = 0;
  int num;

  if( !zPH3DConvexDecomp( ph, &list ) ) return -1;
  num = zListSize(&list);
  zListForEach( &list, cp ){
    if( !zPH3DIsClosed( &cp->data ) || !zPH3DIsConvex( &cp->data ) ) num = -1;
    vol += zPH3DVolume( &cp->data );
  }
  if( !zIsTol( vol / zPH3DVolume( ph ) - 1, TOL ) || !check_point( ph, &list, 100 ) ) num = -1;
  zPH3DListDestroy( &list );
  return num;
}

/* shapes the necessary numbers of parts of which are known. */
void assert_convex_decomp_boxes(void)
{
  const double box[][6] = { { 0, 0, 0, 1, 2, 3 } };
  const double lshape[][6] = { { 0, 0, 0, 2, 1, 1 }, { 0, 0, 0, 1, 3, 1 } };
  const double frame[][6] = { { 0, 0, 0, 4, 1, 1 }, { 0, 3, 0, 4, 4, 1 }, { 0, 0, 0, 1, 4, 1 }, { 3, 0, 0, 4, 4, 1 } };
  const double cross[][6] = { {-3,-1,-1, 3, 1, 1 }, {-1,-3,-1, 1, 3, 1 }, {-1,-1,-3, 1, 1, 3 } };
  const double table[][6] = { { 0, 0, 3, 6, 4, 3.5 }, { 0, 0, 0, 0.5, 0.5, 3 }, { 5.5, 0, 0, 6, 0.5, 3 }, { 0, 3.5, 0, 0.5, 4, 3 }, { 5.5, 3.5, 0, 6, 4, 3 } };
  const double separate[][6] = { { 0, 0, 0, 1, 1, 1 }, { 2, 0, 0, 3, 1, 1 }, { 0, 5, 0, 1, 6, 1 } };
  const double cavity[][6] = { { 0, 0, 0, 3, 3, 1 }, { 0, 0, 2, 3, 3, 3 }, { 0, 0, 1, 1, 3, 2 }, { 2, 0, 1, 3, 3, 2 }, { 1, 0, 1, 2, 1, 2 }, { 1, 2, 1, 2, 3, 2 } };
  const struct{
    const double (*box)[6];
    int n, num;
  } shape[] = {
    { box, 1, 1 }, { lshape, 2, 2 }, { frame, 4, 4 }, { cross, 3, 5 }, { table, 5, 5 }, { separate, 3, 3 }, { cavity, 6, 6 },
  };
  zPH3D ph;
  int i, j;
  bool result = true;

  for( i=0; i<7; i++ )
    for( j=0; j<10; j++ ){
      create_boxes( &ph, shape[i].box, shape[i].n );
      xform_rand( &ph );
      if( decomp( &ph ) != shape[i].num ) result = false;
      zPH3DDestroy( &ph );
    }
  zAssert( zPH3DConvexDecomp (union of boxes), result );
}

void assert_convex_decomp_ring(void)
{
  zVec3D loop[] = { _vec3D_( 2, 0, 0 ), _vec3D_( 3, 0, 0 ), _vec3D_( 3, 0, 1 ), _vec3D_( 2, 0, 1 ) };
  zVec3D center = _vec3D_( 0, 0, 0 ), axis = _vec3D_( 0, 0, 1 );
  zPH3D ph;
  int i;
  bool result = true;

  for( i=0; i<10; i++ ){
    zPH3DCreateTorus( &ph, loop, 4, 12, &center, &axis );
    if( zPH3DVolume( &ph ) < 0 ) zPH3DFlipDRC( &ph );
    xform_rand( &ph );
    if( decomp( &ph ) != 12 ) result = false;
    zPH3DDestroy( &ph );
  }
  zAssert( zPH3DConvexDecomp (ring), result );
}

/* Schoenhardt's polyhedron, which cannot be divided into tetrahedra without additional vertices. */
void assert_convex_decomp_schoenhardt(void)
{
  const int face[][3] = { {0,2,1}, {3,4,5}, {0,1,4}, {0,4,3}, {1,2,5}, {1,5,4}, {2,0,3}, {2,3,5} };
  zPH3D ph;
  int i, num;
  bool result = true;

  for( i=0; i<10; i++ ){
    zPH3DAlloc( &ph, 6, 8 );
    for( num=0; num<3; num++ ){
      zVec3DCreate( zPH3DVert(&ph,num),   cos(zPIx2*num/3), sin(zPIx2*num/3), 0 );
      zVec3DCreate( zPH3DVert(&ph,num+3), cos(zPIx2*num/3+zPI/6), sin(zPIx2*num/3+zPI/6), 1 );
    }
    for( num=0; num<8; num++ )
      zTri3DCreate( zPH3DFace(&ph,num), zPH3DVert(&ph,face[num][0]), zPH3DVert(&ph,face[num][1]), zPH3DVert(&ph,face[num][2]) );
    xform_rand( &ph );
    if( ( num = decomp( &ph ) ) < 2 || num > 8 ) result = false;
    zPH3DDestroy( &ph );
  }
  zAssert( zPH3DConvexDecomp (Schoenhardt polyhedron), result );
}

/* random boxes, some edges of which can be shared by four faces. */
void assert_convex_decomp_random(void)
{
  double box[6][6];
  zPH3D ph;
  int i, j, k;
  bool result = true;

  for( i=0; i<100; i++ ){
    for( j=0; j<6; j++ )
      for( k=0; k<3; k++ ){
        box[j][k] = zRandI( 0, 7 );
        box[j][k+3] = box[j][k] + zRandI( 2, 6 );
      }
    create_boxes( &ph, (const double (*)[6])box, 6 );
    xform_rand( &ph );
    if( decomp( &ph ) < 1 ) result = false;
    zPH3DDestroy( &ph );
  }
  zAssert( zPH3DConvexDecomp (random), result );
}

/* two boxes that share only an edge */
void assert_convex_decomp_nonmanifold(void)
{
  const double box[][6] = { { 0, 0, 0, 1, 1, 1 }, { 1, 1, 0, 2, 2, 1 } };
  zPH3D ph;
  bool result;

  create_boxes( &ph, box, 2 );
  xform_rand( &ph );
  result = decomp( &ph ) == 2;
  zPH3DDestroy( &ph );
  zAssert( zPH3DConvexDecomp (non-manifold), result );
}

void assert_convex_decomp_invalid(void)
{
  zVec3D bottom[] = { _vec3D_( 0, 0, 0 ), _vec3D_( 2, 0, 0 ), _vec3D_( 2, 2, 0 ), _vec3D_( 0, 2, 0 ) };
  zVec3D shift = _vec3D_( 0, 0, 2 ), d = _vec3D_( 1, 1, 1 );
  zPH3D ph, twin;
  zPH3DList list;
  bool result_open, result_inverted, result_intersect, result_empty;
  int i, j, n;

  zPH3DCreatePrism( &ph, bottom, 4, &shift );
  if( zPH3DVolume( &ph ) < 0 ) zPH3DFlipDRC( &ph );
  n = zPH3DVertNum(&ph);
  /* two boxes that intersect each other */
  zPH3DAlloc( &twin, 2*n, 2*zPH3DFaceNum(&ph) );
  for( i=0; i<n; i++ ){
    zVec3DCopy( zPH3DVert(&ph,i), zPH3DVert(&twin,i) );
    zVec3DAdd( zPH3DVert(&ph,i), &d, zPH3DVert(&twin,n+i) );
  }
  for( i=0; i<2*zPH3DFaceNum(&ph); i++ ){
    j = i % zPH3DFaceNum(&ph);
    zTri3DCreate( zPH3DFace(&twin,i),
      zPH3DVert(&twin,zPH3DFaceVert(&ph,j,0)-zPH3DVertBuf(&ph)+(i==j?0:n)),
      zPH3DVert(&twin,zPH3DFaceVert(&ph,j,1)-zPH3DVertBuf(&ph)+(i==j?0:n)),
      zPH3DVert(&twin,zPH3DFaceVert(&ph,j,2)-zPH3DVertBuf(&ph)+(i==j?0:n)) );
  }
  zEchoOff(); /* error messages are expected below */
  result_intersect = !zPH3DConvexDecomp( &twin, &list ) && zListIsEmpty(&list);
  zPH3DDestroy( &twin );
  zPH3DFlipDRC( &ph );
  result_inverted = !zPH3DConvexDecomp( &ph, &list ) && zListIsEmpty(&list);
  zPH3DFlipDRC( &ph );
  zPH3DSetFaceNum( &ph, zPH3DFaceNum(&ph) - 1 );
  result_open = !zPH3DConvexDecomp( &ph, &list ) && zListIsEmpty(&list);
  zPH3DDestroy( &ph );
  result_empty = !zPH3DConvexDecomp( &ph, &list ) && zListIsEmpty(&list);
  zEchoOn();
  zAssert( zPH3DConvexDecomp (self-intersecting), result_intersect );
  zAssert( zPH3DConvexDecomp (inverted), result_inverted );
  zAssert( zPH3DConvexDecomp (open), result_open );
  zAssert( zPH3DConvexDecomp (empty), result_empty );
}

int main(void)
{
  zRandInit();
  assert_convex_decomp_boxes();
  assert_convex_decomp_ring();
  assert_convex_decomp_schoenhardt();
  assert_convex_decomp_random();
  assert_convex_decomp_nonmanifold();
  assert_convex_decomp_invalid();
  return 0;
}
