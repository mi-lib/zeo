#include <zeo/zeo.h>

/* a constant vector, which is initialized by the constructor in C++. */
#ifdef __cplusplus
#define _vec3D_(x,y,z) { x, y, z }
#else
#define _vec3D_(x,y,z) { { x, y, z } }
#endif /* __cplusplus */

void assert_ph3d_closestpoint(void)
{
  zShape3D shape1, shape2;
  zVec3D point, cp1, cp2, error;
  double dist1, dist2;
  int i;
  const int n = 1000;
  bool result = true;

  zShape3DBoxCreateAlign( &shape1, ZVEC3DZERO, 1, 1, 1 );
  zShape3DClone( &shape1, &shape2, NULL );
  zShape3DToPH( &shape2 );
  for( i=0; i<n; i++ ){
    zVec3DCreate( &point, zRandF(-3,3), zRandF(-3,3), zRandF(-3,3) );
    dist1 = zShape3DClosest( &shape1, &point, &cp1 );
    dist2 = zShape3DClosest( &shape2, &point, &cp2 );
    if( !zVec3DEqual( &cp1, &cp2 ) ){
      eprintf( "sample       " ); zVec3DFPrint( stderr, &point );
      eprintf( "(box)        " ); zVec3DValueFPrint( stderr, &cp1 ); eprintf( " distance = %g\n", dist1 );
      eprintf( "(polyhedron) " ); zVec3DValueFPrint( stderr, &cp2 ); eprintf( " distance = %g\n", dist2 );
      zVec3DSub( &cp1, &cp2, &error );
      eprintf( "error = " );
      zVec3DFPrint( stderr, &error );
      result = false;
    }
  }
  zShape3DDestroy( &shape1 );
  zShape3DDestroy( &shape2 );
  zAssert( zShape3DClosest (box x polyhedron), result );
}

/* distance from a point to an axis-aligned box [min,max], and the closest point. */
double box_closest(const zVec3D *min, const zVec3D *max, const zVec3D *p, zVec3D *cp)
{
  int k;

  for( k=0; k<3; k++ )
    cp->e[k] = p->e[k] < min->e[k] ? min->e[k] : ( p->e[k] > max->e[k] ? max->e[k] : p->e[k] );
  return zVec3DDist( p, cp );
}

/* a non-convex L-shaped prism, which is the union of two boxes. */
void assert_ph3d_closest_nonconvex(void)
{
  zVec3D bottom[] = {
    _vec3D_( 0, 0, 0 ), _vec3D_( 2, 0, 0 ), _vec3D_( 2, 1, 0 ), _vec3D_( 1, 1, 0 ), _vec3D_( 1, 2, 0 ), _vec3D_( 0, 2, 0 ),
  };
  zVec3D shift = _vec3D_( 0, 0, 1 );
  zVec3D min1 = _vec3D_( 0, 0, 0 ), max1 = _vec3D_( 2, 1, 1 ), min2 = _vec3D_( 0, 0, 0 ), max2 = _vec3D_( 1, 2, 1 );
  zPH3D ph;
  zVec3D p, cp, cp1, cp2;
  double d, d1, d2, margin = 0.1;
  int i, n = 10000;
  bool inside, result_closest = true, result_inside = true, result_margin = true;

  zPH3DCreatePrism( &ph, bottom, 6, &shift );
  for( i=0; i<n; i++ ){
    zVec3DCreate( &p, zRandF(-1,3), zRandF(-1,3), zRandF(-1,2) );
    d1 = box_closest( &min1, &max1, &p, &cp1 );
    d2 = box_closest( &min2, &max2, &p, &cp2 );
    inside = zIsTiny( d1 ) || zIsTiny( d2 );
    d = zPH3DClosest( &ph, &p, &cp );
    if( inside ){
      if( !zIsTiny( d ) || !zVec3DEqual( &cp, &p ) ) result_closest = false;
    } else
    if( !zIsTiny( d - zMin( d1, d2 ) ) || !zVec3DEqual( &cp, d1 < d2 ? &cp1 : &cp2 ) ) result_closest = false;
    if( zPH3DPointIsInside( &ph, &p, 0 ) != inside ) result_inside = false;
    if( zPH3DPointIsInside( &ph, &p, margin ) != ( inside || zMin( d1, d2 ) < margin ) ) result_margin = false;
  }
  zPH3DDestroy( &ph );
  zAssert( zPH3DClosest (non-convex polyhedron), result_closest );
  zAssert( zPH3DPointIsInside (non-convex polyhedron), result_inside );
  zAssert( zPH3DPointIsInside (non-convex polyhedron with a margin), result_margin );
}

/* a box with a negative margin and a planar convex hull of points on a square. */
void assert_ph3d_closest_degenerate(void)
{
  zVec3D min = _vec3D_( -1, -1, 0 ), max = _vec3D_( 1, 1, 0 ), bmin = _vec3D_( -1, -1, -1 ), bmax = _vec3D_( 1, 1, 1 );
  zVec3DData data;
  zShape3D box;
  zPH3D ph;
  zVec3D p, cp, cpt;
  double d, depth, margin = -0.2;
  int i, k, n = 10000;
  bool result_planar = true, result_planar_inside = true, result_shrink = true, result_signed = true;

  zVec3DDataInitList( &data );
  for( i=0; i<100; i++ ){
    zVec3DCreate( &p, zRandF(-1,1), zRandF(-1,1), 0 );
    if( i < 4 ) zVec3DCreate( &p, i % 2 ? 1 : -1, i / 2 ? 1 : -1, 0 ); /* corners */
    zVec3DDataAdd( &data, &p );
  }
  zVec3DDataConvexHull( &data, &ph );
  for( i=0; i<n; i++ ){
    zVec3DCreate( &p, zRandF(-2,2), zRandF(-2,2), i % 2 ? 0 : zRandF(-1,1) );
    d = zPH3DClosest( &ph, &p, &cp );
    if( !zIsTiny( d - box_closest( &min, &max, &p, &cpt ) ) || !zVec3DEqual( &cp, &cpt ) ) result_planar = false;
    if( zPH3DPointIsInside( &ph, &p, 0 ) ) result_planar_inside = false; /* no inside area */
    if( !zIsTiny( zPH3DSignedDistFromPoint( &ph, &p ) - d ) ) result_planar_inside = false;
  }
  zPH3DDestroy( &ph );
  zVec3DDataDestroy( &data );
  zShape3DBoxCreateAlign( &box, ZVEC3DZERO, 2, 2, 2 );
  zShape3DToPH( &box );
  for( i=0; i<n; i++ ){
    zVec3DCreate( &p, zRandF(-1.5,1.5), zRandF(-1.5,1.5), zRandF(-1.5,1.5) );
    for( depth=HUGE_VAL, k=0; k<3; k++ )
      depth = zMin( depth, zMin( p.e[k] - bmin.e[k], bmax.e[k] - p.e[k] ) );
    if( zPH3DPointIsInside( zShape3DPH(&box), &p, margin ) != ( depth > -margin ) ) result_shrink = false;
    /* the signed distance is the negative of the depth inside, and the distance outside */
    if( !zIsTiny( zPH3DSignedDistFromPoint( zShape3DPH(&box), &p ) -
        ( depth > 0 ? -depth : box_closest( &bmin, &bmax, &p, &cpt ) ) ) ) result_signed = false;
  }
  zShape3DDestroy( &box );
  zAssert( zPH3DClosest (planar polyhedron), result_planar );
  zAssert( zPH3DPointIsInside (planar polyhedron), result_planar_inside );
  zAssert( zPH3DPointIsInside (negative margin), result_shrink );
  zAssert( zPH3DSignedDistFromPoint (box), result_signed );
}

void assert_ph3d_aabb(void)
{
  zVec3DData data;
  zVec3D p;
  zPH3D ph;
  zAABox3D aabb1, aabb2;
  int i, k;
  bool result = true;
  const int pointnum = 100;

  for( k=0; k<2; k++ ){ /* the second set of points does not surround the origin */
    zVec3DDataInitList( &data );
    for( i=0; i<pointnum; i++ ){
      if( k == 0 )
        zVec3DCreate( &p, zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
      else
        zVec3DCreate( &p, zRandF(10,20), zRandF(-20,-10), zRandF(5,10) );
      zVec3DDataAdd( &data, &p );
    }
    zVec3DDataConvexHull( &data, &ph );
    if( !zPH3DAABB( &ph, &aabb1 ) ) result = false;
    zVec3DDataAABB( &data, &aabb2, NULL );
    zVec3DDataDestroy( &data );
    zPH3DDestroy( &ph );
    if( !zAABox3DEqual( &aabb1, &aabb2 ) ) result = false;
  }
  zPH3DInit( &ph );
  if( zPH3DAABB( &ph, &aabb1 ) || !zAABox3DEqual( &aabb1, zAABox3DInit( &aabb2 ) ) ) result = false;
  zAssert( zPH3DAABB, result );
}

void assert_ph3d_is_closed(void)
{
  zVec3DData data;
  zVec3D p;
  zPH3D ph;
  zTri3D tri;
  int i;
  const int pointnum = 100;
  bool result_closed, result_flipped, result_open, result_twisted, result_duplicate, result_nonmanifold;

  zVec3DDataInitList( &data );
  for( i=0; i<pointnum; i++ ){
    zVec3DCreate( &p, zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
    zVec3DDataAdd( &data, &p );
  }
  zVec3DDataConvexHull( &data, &ph );
  zVec3DDataDestroy( &data );
  result_closed = zPH3DIsClosed( &ph );
  zPH3DFlipDRC( &ph );
  result_flipped = zPH3DIsClosed( &ph );
  /* a face removed */
  zCopy( zTri3D, zPH3DFace(&ph,0), &tri );
  zPH3DSetFaceNum( &ph, zPH3DFaceNum(&ph) - 1 );
  result_open = !zPH3DIsClosed( &ph );
  zPH3DSetFaceNum( &ph, zPH3DFaceNum(&ph) + 1 );
  /* a face flipped */
  zTri3DFlip( &tri, zPH3DFace(&ph,0) );
  result_twisted = !zPH3DIsClosed( &ph );
  zCopy( zTri3D, &tri, zPH3DFace(&ph,0) );
  zPH3DDestroy( &ph );
  /* a tetrahedron, and the same one with a duplicate vertex used in a face */
  zPH3DAlloc( &ph, 5, 4 );
  zVec3DCreate( zPH3DVert(&ph,0), 0, 0, 0 );
  zVec3DCreate( zPH3DVert(&ph,1), 1, 0, 0 );
  zVec3DCreate( zPH3DVert(&ph,2), 0, 1, 0 );
  zVec3DCreate( zPH3DVert(&ph,3), 0, 0, 1 );
  zVec3DCopy( zPH3DVert(&ph,0), zPH3DVert(&ph,4) );
  zTri3DCreate( zPH3DFace(&ph,0), zPH3DVert(&ph,0), zPH3DVert(&ph,2), zPH3DVert(&ph,1) );
  zTri3DCreate( zPH3DFace(&ph,1), zPH3DVert(&ph,0), zPH3DVert(&ph,1), zPH3DVert(&ph,3) );
  zTri3DCreate( zPH3DFace(&ph,2), zPH3DVert(&ph,0), zPH3DVert(&ph,3), zPH3DVert(&ph,2) );
  zTri3DCreate( zPH3DFace(&ph,3), zPH3DVert(&ph,1), zPH3DVert(&ph,2), zPH3DVert(&ph,3) );
  result_closed = result_closed && zPH3DIsClosed( &ph );
  zTri3DCreate( zPH3DFace(&ph,2), zPH3DVert(&ph,4), zPH3DVert(&ph,3), zPH3DVert(&ph,2) );
  result_duplicate = !zPH3DIsClosed( &ph );
  zPH3DDestroy( &ph );
  /* two tetrahedra sharing an edge, which is shared by four faces */
  zPH3DAlloc( &ph, 6, 8 );
  zVec3DCreate( zPH3DVert(&ph,0), 0, 0, 0 );
  zVec3DCreate( zPH3DVert(&ph,1), 0, 0, 1 );
  zVec3DCreate( zPH3DVert(&ph,2), 1, 0, 0 );
  zVec3DCreate( zPH3DVert(&ph,3), 0, 1, 0 );
  zVec3DCreate( zPH3DVert(&ph,4), -1, 0, 0 );
  zVec3DCreate( zPH3DVert(&ph,5), 0, -1, 0 );
  for( i=0; i<2; i++ ){
    zTri3DCreate( zPH3DFace(&ph,4*i  ), zPH3DVert(&ph,0), zPH3DVert(&ph,2*i+3), zPH3DVert(&ph,2*i+2) );
    zTri3DCreate( zPH3DFace(&ph,4*i+1), zPH3DVert(&ph,0), zPH3DVert(&ph,2*i+2), zPH3DVert(&ph,1) );
    zTri3DCreate( zPH3DFace(&ph,4*i+2), zPH3DVert(&ph,0), zPH3DVert(&ph,1), zPH3DVert(&ph,2*i+3) );
    zTri3DCreate( zPH3DFace(&ph,4*i+3), zPH3DVert(&ph,1), zPH3DVert(&ph,2*i+2), zPH3DVert(&ph,2*i+3) );
  }
  result_nonmanifold = zPH3DIsClosed( &ph ) && zIsTol( zPH3DVolume( &ph ) - 1.0/3, zTOL );
  zPH3DDestroy( &ph );
  zAssert( zPH3DIsClosed, result_closed && result_flipped && result_open && result_twisted && result_duplicate && result_nonmanifold );
}

/* tetrahedron at a position. */
void create_tetrahedron(zPH3D *ph, int offset, double x)
{
  zVec3DCreate( zPH3DVert(ph,offset  ), x, 0, 0 );
  zVec3DCreate( zPH3DVert(ph,offset+1), x+1, 0, 0 );
  zVec3DCreate( zPH3DVert(ph,offset+2), x, 1, 0 );
  zVec3DCreate( zPH3DVert(ph,offset+3), x, 0, 1 );
  zTri3DCreate( zPH3DFace(ph,offset  ), zPH3DVert(ph,offset), zPH3DVert(ph,offset+2), zPH3DVert(ph,offset+1) );
  zTri3DCreate( zPH3DFace(ph,offset+1), zPH3DVert(ph,offset), zPH3DVert(ph,offset+1), zPH3DVert(ph,offset+3) );
  zTri3DCreate( zPH3DFace(ph,offset+2), zPH3DVert(ph,offset), zPH3DVert(ph,offset+3), zPH3DVert(ph,offset+2) );
  zTri3DCreate( zPH3DFace(ph,offset+3), zPH3DVert(ph,offset+1), zPH3DVert(ph,offset+2), zPH3DVert(ph,offset+3) );
}

/* convex hull of points on a spheroid centered at the origin, which is always convex. */
void create_spheroid_ph(zPH3D *ph, int n, double r, double rz)
{
  zVec3DData data;
  zVec3D p;
  int i;

  zVec3DDataInitList( &data );
  for( i=0; i<n; i++ ){
    zVec3DCreatePolar( &p, 1, acos( zRandF(-1,1) ), zRandF(-zPI,zPI) );
    zVec3DCreate( &p, r * p.c.x, r * p.c.y, rz * p.c.z );
    zVec3DDataAdd( &data, &p );
  }
  zVec3DDataConvexHull( &data, ph );
  zVec3DDataDestroy( &data );
}

/* a polyhedron dimpled at a face, which is divided into three triangles by its barycenter pulled toward
 * a point strictly inside of the polyhedron. The pulled point is strictly inside of the convex hull,
 * so that the dimpled polyhedron is never convex, and the dimple does not intersect the other faces. */
bool dimple_ph(const zPH3D *src, int f, const zVec3D *center, double ratio, zPH3D *dest)
{
  zVec3D g;
  int i, j, n, id[3];

  if( !zPH3DAlloc( dest, ( n = zPH3DVertNum(src) ) + 1, zPH3DFaceNum(src) + 2 ) ) return false;
  for( i=0; i<n; i++ ) zVec3DCopy( zPH3DVert(src,i), zPH3DVert(dest,i) );
  zTri3DBarycenter( zPH3DFace(src,f), &g );
  zVec3DInterDiv( &g, center, ratio, zPH3DVert(dest,n) );
  for( i=0; i<3; i++ ) id[i] = zPH3DFaceVert(src,f,i) - zPH3DVertBuf(src);
  for( j=0, i=0; i<zPH3DFaceNum(src); i++ ){
    if( i == f ) continue;
    zTri3DCreate( zPH3DFace(dest,j++), zPH3DVert(dest,zPH3DFaceVert(src,i,0)-zPH3DVertBuf(src)),
      zPH3DVert(dest,zPH3DFaceVert(src,i,1)-zPH3DVertBuf(src)), zPH3DVert(dest,zPH3DFaceVert(src,i,2)-zPH3DVertBuf(src)) );
  }
  for( i=0; i<3; i++ )
    zTri3DCreate( zPH3DFace(dest,j++), zPH3DVert(dest,n), zPH3DVert(dest,id[i]), zPH3DVert(dest,id[(i+1)%3]) );
  return true;
}

/* a tetrahedron with a degenerate face: the edge between the vertices 0 and 1 is divided by its
 * midpoint 4, and the face ( 0, 4, 1 ) of zero area is inserted on the other side of the edge. */
void create_tetrahedron_degenerate(zPH3D *ph)
{
  zPH3DAlloc( ph, 5, 6 );
  zVec3DCreate( zPH3DVert(ph,0), 0, 0, 0 );
  zVec3DCreate( zPH3DVert(ph,1), 1, 0, 0 );
  zVec3DCreate( zPH3DVert(ph,2), 0, 1, 0 );
  zVec3DCreate( zPH3DVert(ph,3), 0, 0, 1 );
  zVec3DCreate( zPH3DVert(ph,4), 0.5, 0, 0 );
  zTri3DCreate( zPH3DFace(ph,0), zPH3DVert(ph,0), zPH3DVert(ph,2), zPH3DVert(ph,4) );
  zTri3DCreate( zPH3DFace(ph,1), zPH3DVert(ph,4), zPH3DVert(ph,2), zPH3DVert(ph,1) );
  zTri3DCreate( zPH3DFace(ph,2), zPH3DVert(ph,0), zPH3DVert(ph,4), zPH3DVert(ph,1) );
  zTri3DCreate( zPH3DFace(ph,3), zPH3DVert(ph,0), zPH3DVert(ph,1), zPH3DVert(ph,3) );
  zTri3DCreate( zPH3DFace(ph,4), zPH3DVert(ph,0), zPH3DVert(ph,3), zPH3DVert(ph,2) );
  zTri3DCreate( zPH3DFace(ph,5), zPH3DVert(ph,1), zPH3DVert(ph,2), zPH3DVert(ph,3) );
}

/* a polyhedron with an additional face of zero area: the k-th edge of the f-th face is divided at a ratio,
 * and the face made of the edge and the dividing point is inserted on the other side of the edge. */
bool insert_degenerate_face(const zPH3D *src, int f, int k, double ratio, zPH3D *dest)
{
  int i, j, n, m, id[3];

  n = zPH3DVertNum(src);
  m = zPH3DFaceNum(src);
  if( !zPH3DAlloc( dest, n + 1, m + 2 ) ) return false;
  for( i=0; i<n; i++ ) zVec3DCopy( zPH3DVert(src,i), zPH3DVert(dest,i) );
  for( i=0; i<m; i++ ){
    for( j=0; j<3; j++ ) id[j] = zPH3DFaceVert(src,i,j) - zPH3DVertBuf(src);
    zTri3DCreate( zPH3DFace(dest,i), zPH3DVert(dest,id[0]), zPH3DVert(dest,id[1]), zPH3DVert(dest,id[2]) );
  }
  for( j=0; j<3; j++ ) id[j] = zPH3DFaceVert(src,f,(k+j)%3) - zPH3DVertBuf(src);
  zVec3DInterDiv( zPH3DVert(dest,id[0]), zPH3DVert(dest,id[1]), ratio, zPH3DVert(dest,n) );
  zTri3DCreate( zPH3DFace(dest,f), zPH3DVert(dest,id[0]), zPH3DVert(dest,n), zPH3DVert(dest,id[2]) );
  zTri3DCreate( zPH3DFace(dest,m), zPH3DVert(dest,n), zPH3DVert(dest,id[1]), zPH3DVert(dest,id[2]) );
  zTri3DCreate( zPH3DFace(dest,m+1), zPH3DVert(dest,id[0]), zPH3DVert(dest,id[1]), zPH3DVert(dest,n) );
  return true;
}

/* insert faces of zero area to a polyhedron at randomly chosen edges. */
bool insert_degenerate_faces_rand(zPH3D *ph, int num)
{
  zPH3D tmp;

  for( ; num>0; num-- ){
    if( !insert_degenerate_face( ph, zRandI(0,zPH3DFaceNum(ph)-1), zRandI(0,2), zRandF(0.1,0.9), &tmp ) ) return false;
    zPH3DDestroy( ph );
    *ph = tmp;
  }
  return true;
}

/* a thin plate of the thickness h with a bottom of n vertices, which is rotated and translated. */
void create_plate(zPH3D *ph, zVec3D bottom[], int n, double h, double offset)
{
  zVec3D shift;
  zMat3D r;
  int i;

  zVec3DCreate( &shift, 0, 0, h );
  zPH3DCreatePrism( ph, bottom, n, &shift );
  zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
  for( i=0; i<zPH3DVertNum(ph); i++ ){
    zMulMat3DVec3DDRC( &r, zPH3DVert(ph,i) );
    zPH3DVert(ph,i)->c.x += offset;
  }
  for( i=0; i<zPH3DFaceNum(ph); i++ ) zTri3DCalcNorm( zPH3DFace(ph,i) );
}

/* thin plates, the normal vectors of side faces of which are not reliable due to rounding errors. */
void assert_ph3d_is_convex_plate(void)
{
  zVec3D square[] = {
    _vec3D_( 0, 0, 0 ), _vec3D_( 2, 0, 0 ), _vec3D_( 2, 2, 0 ), _vec3D_( 0, 2, 0 ),
  };
  zVec3D lshape[] = {
    _vec3D_( 0, 0, 0 ), _vec3D_( 2, 0, 0 ), _vec3D_( 2, 1, 0 ), _vec3D_( 1, 1, 0 ), _vec3D_( 1, 2, 0 ), _vec3D_( 0, 2, 0 ),
  };
  zPH3D ph;
  double h, offset;
  int i;
  const int testnum = 1000;
  bool result_convex = true, result_nonconvex = true;

  for( i=0; i<testnum; i++ ){
    h = pow( 10, zRandF(-11,0) );
    offset = i % 2 ? 100 : 0;
    create_plate( &ph, square, 4, h, offset );
    if( !zPH3DIsConvex( &ph ) ) result_convex = false;
    zPH3DDestroy( &ph );
    create_plate( &ph, lshape, 6, h, offset );
    if( zPH3DIsConvex( &ph ) ) result_nonconvex = false;
    zPH3DDestroy( &ph );
  }
  zAssert( zPH3DIsConvex (thin square plates), result_convex );
  zAssert( zPH3DIsConvex (thin L-shaped plates), result_nonconvex );
}

/* a thin box far from the origin, the coordinates of which are represented without rounding errors. */
void assert_ph3d_volume_barycenter_far(void)
{
  zBox3D box;
  zVec3D c, bc;
  zPH3D ph;
  double h = 1.0 / 1024;

  zVec3DCreate( &c, 100000, -200000, 300000 );
  zBox3DCreateAlign( &box, &c, 2, 4, h );
  zBox3DToPH( &box, &ph );
  zAssert( zPH3DVolume (thin box far from the origin), zIsTiny( zPH3DVolume( &ph ) - 8 * h ) );
  zPH3DBarycenter( &ph, &bc );
  zAssert( zPH3DBarycenter (thin box far from the origin), zVec3DEqual( &bc, &c ) );
  zPH3DDestroy( &ph );
}

/* relative error of an inertia tensor. */
bool check_inertia(const zMat3D *inertia, const zMat3D *ans, double tol)
{
  zMat3D err;

  zMat3DSub( inertia, ans, &err );
  return zMat3DNorm( &err ) <= tol * zMat3DNorm( ans );
}

/* boxes at various distances from the origin, the coordinates of which are represented without
 * rounding errors, compared with the analytical solutions. */
void assert_ph3d_inertia(void)
{
  zBox3D box;
  zVec3D c;
  zPH3D ph;
  zMat3D inertia, i_bary, i_org;
  double h, m;
  const double density = 3, tol = 1.0e-6;
  int i, k;
  bool result_bary = true, result_bary_mass = true, result_org = true, result_org_mass = true;

  for( k=0; k<2; k++ ){
    h = k == 0 ? 6 : 1.0 / 1024;
    m = density * 2 * 4 * h;
    for( i=0; i<=16; i+=4 ){
      zVec3DCreate( &c, 1 << i, -( 2 << i ), 3 << i );
      zBox3DCreateAlign( &box, &c, 2, 4, h );
      zBox3DToPH( &box, &ph );
      zMat3DCreate( &i_bary, m*(16+h*h)/12, 0, 0, 0, m*(4+h*h)/12, 0, 0, 0, m*20/12 );
      zMat3DCatVec3DDoubleOuterProd( &i_bary, -m, &c, &i_org );
      zPH3DBaryInertia( &ph, density, &inertia );
      if( !check_inertia( &inertia, &i_bary, tol ) ) result_bary = false;
      zPH3DBaryInertiaMass( &ph, m, &inertia );
      if( !check_inertia( &inertia, &i_bary, tol ) ) result_bary_mass = false;
      zPH3DInertia( &ph, density, &inertia );
      if( !check_inertia( &inertia, &i_org, tol ) ) result_org = false;
      zPH3DInertiaMass( &ph, m, &inertia );
      if( !check_inertia( &inertia, &i_org, tol ) ) result_org_mass = false;
      zPH3DDestroy( &ph );
    }
  }
  zAssert( zPH3DBaryInertia, result_bary );
  zAssert( zPH3DBaryInertiaMass, result_bary_mass );
  zAssert( zPH3DInertia, result_org );
  zAssert( zPH3DInertiaMass, result_org_mass );
}

void assert_ph3d_is_convex(void)
{
  zVec3D c;
  zPH3D ph, phd;
  zSphere3D sphere;
  int i;
  double scale;
  const int testnum = 100;
  bool result_convex = true, result_dimpled = true, result_sphere = true, result_empty;
  bool result_degenerate, result_degenerate_dimpled, result_apart, result_nonmanifold;

  for( i=0; i<testnum; i++ ){
    /* a convex polyhedron and the one dimpled at a face */
    scale = pow( 10, zRandF(-3,3) );
    create_spheroid_ph( &ph, zRandI(4,30), scale, scale * zRandF(0.2,5) );
    if( !zPH3DIsConvex( &ph ) ) result_convex = false;
    /* the center of the spheroid might be outside of the convex hull of a few points */
    zPH3DBarycenter( &ph, &c );
    if( !dimple_ph( &ph, zRandI(0,zPH3DFaceNum(&ph)-1), &c, zRandF(0.1,0.5), &phd ) ||
        !zPH3DIsClosed( &phd ) || zPH3DIsConvex( &phd ) ) result_dimpled = false;
    zPH3DDestroy( &phd );
    zPH3DDestroy( &ph );
    /* a polyhedron converted from a sphere, which has coplanar adjacent faces */
    zSphere3DCreate( &sphere, ZVEC3DZERO, scale, zRandI(4,64) );
    zSphere3DToPH( &sphere, &ph );
    if( !zPH3DIsConvex( &ph ) ) result_sphere = false;
    zPH3DDestroy( &ph );
  }
  /* empty polyhedron */
  zPH3DInit( &ph );
  result_empty = !zPH3DIsConvex( &ph );
  /* a tetrahedron with a degenerate face, and the one dimpled at another face */
  create_tetrahedron_degenerate( &ph );
  result_degenerate = zPH3DIsClosed( &ph ) && zPH3DIsConvex( &ph );
  zPH3DBarycenter( &ph, &c );
  result_degenerate_dimpled = dimple_ph( &ph, 5, &c, 0.5, &phd ) && zPH3DIsClosed( &phd ) && !zPH3DIsConvex( &phd );
  zPH3DDestroy( &phd );
  zPH3DDestroy( &ph );
  /* two tetrahedra apart from each other */
  zPH3DAlloc( &ph, 8, 8 );
  create_tetrahedron( &ph, 0, 0 );
  create_tetrahedron( &ph, 4, 3 );
  result_apart = zPH3DIsClosed( &ph ) && !zPH3DIsConvex( &ph );
  zPH3DDestroy( &ph );
  /* two tetrahedra sharing an edge, which is shared by four faces */
  zPH3DAlloc( &ph, 6, 8 );
  zVec3DCreate( zPH3DVert(&ph,0), 0, 0, 0 );
  zVec3DCreate( zPH3DVert(&ph,1), 0, 0, 1 );
  zVec3DCreate( zPH3DVert(&ph,2), 1, 0, 0 );
  zVec3DCreate( zPH3DVert(&ph,3), 0, 1, 0 );
  zVec3DCreate( zPH3DVert(&ph,4), -1, 0, 0 );
  zVec3DCreate( zPH3DVert(&ph,5), 0, -1, 0 );
  for( i=0; i<2; i++ ){
    zTri3DCreate( zPH3DFace(&ph,4*i  ), zPH3DVert(&ph,0), zPH3DVert(&ph,2*i+3), zPH3DVert(&ph,2*i+2) );
    zTri3DCreate( zPH3DFace(&ph,4*i+1), zPH3DVert(&ph,0), zPH3DVert(&ph,2*i+2), zPH3DVert(&ph,1) );
    zTri3DCreate( zPH3DFace(&ph,4*i+2), zPH3DVert(&ph,0), zPH3DVert(&ph,1), zPH3DVert(&ph,2*i+3) );
    zTri3DCreate( zPH3DFace(&ph,4*i+3), zPH3DVert(&ph,1), zPH3DVert(&ph,2*i+2), zPH3DVert(&ph,2*i+3) );
  }
  result_nonmanifold = zPH3DIsClosed( &ph ) && !zPH3DIsConvex( &ph );
  zPH3DDestroy( &ph );
  zAssert( zPH3DIsConvex (convex hulls of points on spheroids), result_convex );
  zAssert( zPH3DIsConvex (dimpled polyhedra), result_dimpled );
  zAssert( zPH3DIsConvex (spheres), result_sphere );
  zAssert( zPH3DIsConvex (empty polyhedron), result_empty );
  zAssert( zPH3DIsConvex (tetrahedron with a degenerate face), result_degenerate );
  zAssert( zPH3DIsConvex (dimpled tetrahedron with a degenerate face), result_degenerate_dimpled );
  zAssert( zPH3DIsConvex (two separate tetrahedra), result_apart );
  zAssert( zPH3DIsConvex (two tetrahedra sharing an edge), result_nonmanifold );
}

void assert_ph3d_is_convex_degenerate(void)
{
  zVec3D c, square[4];
  zPH3D ph, phd, tmp;
  int i, j;
  double scale;
  const int testnum = 200;
  bool result_convex = true, result_box = true, result_dimpled = true, result_hidden = true;

  zVec3DCreate( &square[0], 0, 0, 0 );
  zVec3DCreate( &square[1], 1, 0, 0 );
  zVec3DCreate( &square[2], 1, 1, 0 );
  zVec3DCreate( &square[3], 0, 1, 0 );
  for( i=0; i<testnum; i++ ){
    scale = pow( 10, zRandF(-3,3) );
    create_spheroid_ph( &ph, zRandI(4,30), scale, scale * zRandF(0.2,5) );
    zPH3DBarycenter( &ph, &c );
    /* a polyhedron dimpled at a face */
    if( !dimple_ph( &ph, zRandI(0,zPH3DFaceNum(&ph)-1), &c, zRandF(0.1,0.5), &phd ) ) result_dimpled = false;
    /* convex polyhedra with degenerate faces */
    if( !insert_degenerate_faces_rand( &ph, zRandI(2,8) ) ||
        !zPH3DIsClosed( &ph ) || !zPH3DIsConvex( &ph ) ) result_convex = false;
    zPH3DDestroy( &ph );
    create_plate( &ph, square, 4, pow( 10, zRandF(-9,0) ), i % 2 == 0 ? 0 : 10 );
    if( !insert_degenerate_faces_rand( &ph, zRandI(2,8) ) ||
        !zPH3DIsClosed( &ph ) || !zPH3DIsConvex( &ph ) ) result_box = false;
    zPH3DDestroy( &ph );
    /* all the concave edges, namely, the first edges of the last three faces are hidden by degenerate faces */
    for( j=1; j<=3; j++ ){
      if( !insert_degenerate_face( &phd, zPH3DFaceNum(&phd) - 2*(j-1) - j, 0, zRandF(0.1,0.9), &tmp ) ) result_hidden = false;
      zPH3DDestroy( &phd );
      phd = tmp;
    }
    if( !zPH3DIsClosed( &phd ) || zPH3DIsConvex( &phd ) ) result_hidden = false;
    if( !insert_degenerate_faces_rand( &phd, zRandI(2,8) ) ||
        !zPH3DIsClosed( &phd ) || zPH3DIsConvex( &phd ) ) result_dimpled = false;
    zPH3DDestroy( &phd );
  }
  zAssert( zPH3DIsConvex (convex polyhedra with degenerate faces), result_convex );
  zAssert( zPH3DIsConvex (boxes with degenerate faces), result_box );
  zAssert( zPH3DIsConvex (dimpled polyhedra with degenerate faces), result_dimpled );
  zAssert( zPH3DIsConvex (concave edges hidden by degenerate faces), result_hidden );
}

/* a box [0,200]x[0,3]x[0,40000] of quadrangles and triangles in binary big endian, with values of
 * various types (x of uchar and z of ushort exceed the ranges of char and short) and data to be
 * skipped, and the same file truncated. */
#define PLY_TEST_FILE           "ph3d_test.ply"
#define PLY_TEST_FILE_TRUNCATED "ph3d_test_truncated.ply"
#define PLY_TEST_FILE_OUT       "ph3d_test_out.ply"

bool check_ply_box(zPH3D *ph)
{
  zVec3D v;

  return zPH3DVertNum(ph) == 8 && zPH3DFaceNum(ph) == 12 && zPH3DIsClosed( ph ) &&
         zIsTol( zPH3DVolume( ph ) - 24e6, zTOL * 24e6 ) &&
         zVec3DEqual( zPH3DVert(ph,7), zVec3DCreate( &v, 200, 3, 40000 ) );
}

void assert_ph3d_read_ply(void)
{
  zPH3D ph, ph_out;
  bool result, result_truncated, result_ascii = false, result_bin = false;

  if( ( result = zPH3DReadFilePLY( &ph, PLY_TEST_FILE ) != NULL ) ){
    result = check_ply_box( &ph );
    if( zPH3DWriteFilePLY_ASCII( &ph, PLY_TEST_FILE_OUT ) && zPH3DReadFilePLY( &ph_out, PLY_TEST_FILE_OUT ) ){
      result_ascii = check_ply_box( &ph_out );
      zPH3DDestroy( &ph_out );
    }
    if( zPH3DWriteFilePLY_Bin( &ph, PLY_TEST_FILE_OUT ) && zPH3DReadFilePLY( &ph_out, PLY_TEST_FILE_OUT ) ){
      result_bin = check_ply_box( &ph_out );
      zPH3DDestroy( &ph_out );
    }
    remove( PLY_TEST_FILE_OUT );
    zPH3DDestroy( &ph );
  }
  result_truncated = zPH3DReadFilePLY( &ph, PLY_TEST_FILE_TRUNCATED ) == NULL;
  zAssert( zPH3DReadFilePLY, result );
  zAssert( zPH3DReadFilePLY (truncated file), result_truncated );
  zAssert( zPH3DWriteFilePLY_ASCII + zPH3DReadFilePLY, result_ascii );
  zAssert( zPH3DWriteFilePLY_Bin + zPH3DReadFilePLY, result_bin );
}

#define STL_TEST_FILE "ph3d_test_out.stl"

/* read a string as an ASCII STL file. */
zPH3D *read_stl_string(zPH3D *ph, const char *str)
{
  FILE *fp;
  char name[BUFSIZ];
  zPH3D *ret;

  if( !( fp = fopen( STL_TEST_FILE, "wt" ) ) ) return NULL;
  fputs( str, fp );
  fclose( fp );
  ret = zPH3DReadFileSTL( ph, STL_TEST_FILE, name, BUFSIZ );
  remove( STL_TEST_FILE );
  return ret;
}

#define STL_TEST_FACET1 "facet normal 0 0 1 outer loop vertex 0 0 0 vertex 1 0 0 vertex 0 1 0 endloop endfacet\n"
#define STL_TEST_FACET2 "facet normal 0 0 1 outer loop vertex 1 0 0 vertex 1 1 0 vertex 0 1 0 endloop endfacet\n"
#define STL_TEST_FACET_FEWVERT "facet normal 0 0 1 outer loop vertex 5 0 0 vertex 6 0 0 endloop endfacet\n"
#define STL_TEST_FACET_NOLOOP  "facet normal 0 0 1 endfacet\n"
#define STL_TEST_FACET_NOINIT  "facet normal 0 0 1 outer vertex 5 0 0 vertex 6 0 0 vertex 5 1 0 endloop endfacet\n"

void assert_ph3d_read_stl(void)
{
  zPH3D ph;
  bool result = false, result_noend, result_facet, result_invalid = false, result_empty = false;

  if( read_stl_string( &ph, "solid test\n" STL_TEST_FACET1 STL_TEST_FACET2 "endsolid\n" ) ){
    result = zPH3DVertNum(&ph) == 4 && zPH3DFaceNum(&ph) == 2;
    zPH3DDestroy( &ph );
  }
  zEchoOff();
  /* without the terminator */
  result_noend = read_stl_string( &ph, "solid test\n" STL_TEST_FACET1 STL_TEST_FACET2 ) == NULL;
  /* truncated in the middle of a facet */
  result_facet = read_stl_string( &ph, "solid test\n" STL_TEST_FACET1 "facet normal 0 0 1 outer loop vertex 1 0 0" ) == NULL;
  /* facets with too few vertices, without the loop and without the initiator of the loop */
  if( read_stl_string( &ph, "solid test\n" STL_TEST_FACET_FEWVERT STL_TEST_FACET1
        STL_TEST_FACET_FEWVERT STL_TEST_FACET_NOLOOP STL_TEST_FACET_NOINIT STL_TEST_FACET2 "endsolid\n" ) ){
    result_invalid = zPH3DVertNum(&ph) == 4 && zPH3DFaceNum(&ph) == 2;
    zPH3DDestroy( &ph );
  }
  if( read_stl_string( &ph, "solid test\n" STL_TEST_FACET_FEWVERT "endsolid\n" ) ){
    result_empty = zPH3DVertNum(&ph) == 0 && zPH3DFaceNum(&ph) == 0;
    zPH3DDestroy( &ph );
  }
  zEchoOn();
  zAssert( zPH3DReadFileSTL (ASCII), result );
  zAssert( zPH3DReadFileSTL (truncated ASCII file), result_noend && result_facet );
  zAssert( zPH3DReadFileSTL (invalid facets), result_invalid && result_empty );
}

/* write and read a binary STL file, and check the name of the shape. */
bool check_stl_bin(const char *name, char *namebuf, size_t bufsize, const char *ans)
{
  FILE *fp;
  zPH3D ph, ph_in;
  zVec3D bottom[3], vert;
  bool result = false;

  zVec3DCreate( &bottom[0], 0, 0, 0 );
  zVec3DCreate( &bottom[1], 1, 0, 0 );
  zVec3DCreate( &bottom[2], 0, 1, 0 );
  zVec3DCreate( &vert, 0, 0, 1 );
  zPH3DCreatePyramid( &ph, bottom, 3, &vert );
  if( ( fp = fopen( STL_TEST_FILE, "wb" ) ) ){
    zPH3DFWriteSTL_Bin( fp, &ph, name );
    fclose( fp );
    if( zPH3DReadFileSTL( &ph_in, STL_TEST_FILE, namebuf, bufsize ) ){
      result = zPH3DVertNum(&ph_in) == 4 && zPH3DFaceNum(&ph_in) == 4 && strcmp( namebuf, ans ) == 0;
      zPH3DDestroy( &ph_in );
    }
    remove( STL_TEST_FILE );
  }
  zPH3DDestroy( &ph );
  return result;
}

void assert_ph3d_stl_bin(void)
{
  char name[101], ans[81], buf[BUFSIZ], *smallbuf;
  bool result_small = false;

  memset( name, 'a', 100 ); name[100] = '\0';
  memset( ans, 'a', 80 ); ans[80] = '\0';
  zAssert( zPH3DFWriteSTL_Bin + zPH3DReadFileSTL,
    check_stl_bin( "test", buf, BUFSIZ, "test" ) && check_stl_bin( "", buf, BUFSIZ, "" ) );
  zAssert( zPH3DFWriteSTL_Bin + zPH3DReadFileSTL (long name), check_stl_bin( name, buf, BUFSIZ, ans ) );
  if( ( smallbuf = zAlloc( char, 8 ) ) ){
    result_small = check_stl_bin( "tetrahedron", smallbuf, 8, "tetrahe" );
    zFree( smallbuf );
  }
  zAssert( zPH3DReadFileSTL (small buffer), result_small );
}

#ifdef __ZEO_USE_DAE
#define DAE_TEST_FILE "ph3d_test.dae"

/* a pair of tetrahedra, one in polylist with normals translated, and the other in triangles rotated. */
static const char *dae_tetra =
  "<?xml version=\"1.0\" encoding=\"utf-8\"?>\n"
  "<COLLADA xmlns=\"http://www.collada.org/2005/11/COLLADASchema\" version=\"1.4.1\">\n"
  "<library_geometries>\n"
  "<geometry id=\"tetra1-mesh\"><mesh>\n"
  "<source id=\"tetra1-pos\"><float_array id=\"tetra1-pos-array\" count=\"12\">0 0 0 1 0 0 0 1 0 0 0 1</float_array>\n"
  "<technique_common><accessor source=\"#tetra1-pos-array\" count=\"4\" stride=\"3\">\n"
  "<param name=\"X\" type=\"float\"/><param name=\"Y\" type=\"float\"/><param name=\"Z\" type=\"float\"/>\n"
  "</accessor></technique_common></source>\n"
  "<source id=\"tetra1-nrm\"><float_array id=\"tetra1-nrm-array\" count=\"3\">0 0 1</float_array>\n"
  "<technique_common><accessor source=\"#tetra1-nrm-array\" count=\"1\" stride=\"3\">\n"
  "<param name=\"X\" type=\"float\"/><param name=\"Y\" type=\"float\"/><param name=\"Z\" type=\"float\"/>\n"
  "</accessor></technique_common></source>\n"
  "<vertices id=\"tetra1-vert\"><input semantic=\"POSITION\" source=\"#tetra1-pos\"/></vertices>\n"
  "<polylist count=\"4\">\n"
  "<input semantic=\"VERTEX\" source=\"#tetra1-vert\" offset=\"0\"/>\n"
  "<input semantic=\"NORMAL\" source=\"#tetra1-nrm\" offset=\"1\"/>\n"
  "<vcount>3 3 3 3</vcount><p>0 0 2 0 1 0 0 0 1 0 3 0 0 0 3 0 2 0 1 0 2 0 3 0</p>\n"
  "</polylist></mesh></geometry>\n"
  "<geometry id=\"tetra2-mesh\"><mesh>\n"
  "<source id=\"tetra2-pos\"><float_array id=\"tetra2-pos-array\" count=\"12\">0 0 0 2 0 0 0 2 0 0 0 2</float_array>\n"
  "<technique_common><accessor source=\"#tetra2-pos-array\" count=\"4\" stride=\"3\">\n"
  "<param name=\"X\" type=\"float\"/><param name=\"Y\" type=\"float\"/><param name=\"Z\" type=\"float\"/>\n"
  "</accessor></technique_common></source>\n"
  "<vertices id=\"tetra2-vert\"><input semantic=\"POSITION\" source=\"#tetra2-pos\"/></vertices>\n"
  "<triangles count=\"4\"><input semantic=\"VERTEX\" source=\"#tetra2-vert\" offset=\"0\"/>\n"
  "<p>0 2 1 0 1 3 0 3 2 1 2 3</p></triangles>\n"
  "</mesh></geometry>\n"
  "</library_geometries>\n"
  "<library_visual_scenes><visual_scene id=\"Scene\">\n"
  "<node id=\"t1\"><translate>10 0 0</translate><instance_geometry url=\"#tetra1-mesh\"/></node>\n"
  "<node id=\"t2\"><rotate>0 0 1 90</rotate><scale>1 1 1</scale><instance_geometry url=\"#tetra2-mesh\"/></node>\n"
  "<node id=\"t3\"><matrix>1 0 0 0 0 1 0 0 0 0 1 5 0 0 0 1</matrix><instance_geometry url=\"#unknown\"/></node>\n"
  "</visual_scene></library_visual_scenes>\n"
  "</COLLADA>\n";

/* a source referred by a non-local URI (without #). */
static const char *dae_invalid_uri =
  "<?xml version=\"1.0\"?>\n"
  "<COLLADA version=\"1.4.1\"><library_geometries><geometry id=\"g\"><mesh>\n"
  "<source id=\"pos\"><float_array count=\"9\">0 0 0 1 0 0 0 1 0</float_array>\n"
  "<technique_common><accessor count=\"3\" stride=\"3\"><param name=\"X\"/><param name=\"Y\"/><param name=\"Z\"/></accessor></technique_common></source>\n"
  "<vertices id=\"v\"><input semantic=\"POSITION\" source=\"pos\"/></vertices>\n"
  "<triangles count=\"1\"><input semantic=\"VERTEX\" source=\"#v\" offset=\"0\"/><p>0 1 2</p></triangles>\n"
  "</mesh></geometry></library_geometries>\n"
  "<library_visual_scenes><visual_scene id=\"s\"/></library_visual_scenes></COLLADA>\n";

/* no geometry. */
static const char *dae_no_geometry =
  "<?xml version=\"1.0\"?>\n"
  "<COLLADA version=\"1.4.1\"><library_visual_scenes><visual_scene id=\"s\"/></library_visual_scenes></COLLADA>\n";

zPH3D *read_dae_string(zPH3D *ph, const char *str)
{
  FILE *fp;

  if( !( fp = fopen( DAE_TEST_FILE, "w" ) ) ){
    ZOPENERROR( DAE_TEST_FILE );
    exit( EXIT_FAILURE );
  }
  fputs( str, fp );
  fclose( fp );
  ph = zPH3DReadFileDAE( ph, DAE_TEST_FILE );
  remove( DAE_TEST_FILE );
  return ph;
}

void assert_ph3d_read_dae(void)
{
  zPH3D ph;
  zVec3D min, max;
  int i, k;
  bool result, result_invalid, result_nogeom;

  result = read_dae_string( &ph, dae_tetra ) != NULL &&
    zPH3DVertNum(&ph) == 8 && zPH3DFaceNum(&ph) == 8 &&
    zIsTiny( zPH3DVolume(&ph) - 1.5 ); /* 1/6 + 8/6, positive if the faces face outward */
  if( result ){
    /* translated tetrahedron in [10,11]x[0,1]x[0,1] and rotated one in [-2,0]x[0,2]x[0,2] */
    zVec3DCopy( zPH3DVert(&ph,0), &min );
    zVec3DCopy( zPH3DVert(&ph,0), &max );
    for( i=1; i<zPH3DVertNum(&ph); i++ )
      for( k=0; k<3; k++ ){
        if( zPH3DVert(&ph,i)->e[k] < min.e[k] ) min.e[k] = zPH3DVert(&ph,i)->e[k];
        if( zPH3DVert(&ph,i)->e[k] > max.e[k] ) max.e[k] = zPH3DVert(&ph,i)->e[k];
      }
    if( !zIsTiny( min.c.x + 2 ) || !zIsTiny( min.c.y ) || !zIsTiny( min.c.z ) ||
        !zIsTiny( max.c.x - 11 ) || !zIsTiny( max.c.y - 2 ) || !zIsTiny( max.c.z - 2 ) ) result = false;
  }
  zPH3DDestroy( &ph );
  zEchoOff(); /* error messages are expected below */
  result_invalid = read_dae_string( &ph, dae_invalid_uri ) == NULL;
  result_nogeom = read_dae_string( &ph, dae_no_geometry ) == NULL;
  zEchoOn();
  zAssert( zPH3DReadFileDAE (polylist and triangles), result );
  zAssert( zPH3DReadFileDAE (invalid URI), result_invalid );
  zAssert( zPH3DReadFileDAE (no geometry), result_nogeom );
}
#endif /* __ZEO_USE_DAE */

/* a bottom loop with a duplicated vertex, which is triangulated into fewer triangles than usual. */
void assert_ph3d_create_prism_pyramid(void)
{
  zVec3D bottom[] = {
    _vec3D_( 0, 0, 0 ), _vec3D_( 2, 0, 0 ), _vec3D_( 2, 0, 0 ), _vec3D_( 2, 1, 0 ), _vec3D_( 0, 1, 0 ),
  };
  zVec3D shift = _vec3D_( 0, 0, 1 ), apex = _vec3D_( 1, 0.5, 1 );
  zPH3D ph;

  zPH3DCreatePrism( &ph, bottom, 5, &shift );
  zAssert( zPH3DCreatePrism (degenerate bottom),
    zPH3DFaceNum(&ph) == 14 && zArrayCapacity(zPH3DFaceArray(&ph)) == zPH3DFaceNum(&ph) &&
    zIsTiny( zPH3DVolume(&ph) - 2 ) );
  zPH3DDestroy( &ph );
  zPH3DCreatePyramid( &ph, bottom, 5, &apex );
  zAssert( zPH3DCreatePyramid (degenerate bottom),
    zPH3DFaceNum(&ph) == 7 && zArrayCapacity(zPH3DFaceArray(&ph)) == zPH3DFaceNum(&ph) &&
    zIsTiny( zPH3DVolume(&ph) - 2.0/3 ) );
  zPH3DDestroy( &ph );
}

/* split a polyhedron into separate triangles, each of which has its own vertices. */
void split_faces(const zPH3D *src, zPH3D *dest, double noise)
{
  zVec3D d;
  int i, j, k;

  zPH3DAlloc( dest, 3*zPH3DFaceNum(src), zPH3DFaceNum(src) );
  for( i=0; i<zPH3DFaceNum(src); i++ ){
    for( j=0; j<3; j++ ){
      for( k=0; k<3; k++ ) d.e[k] = zRandF(-noise,noise);
      zVec3DAdd( zPH3DFaceVert(src,i,j), &d, zPH3DVert(dest,3*i+j) );
    }
    zTri3DCreate( zPH3DFace(dest,i), zPH3DVert(dest,3*i), zPH3DVert(dest,3*i+1), zPH3DVert(dest,3*i+2) );
  }
}

void assert_ph3d_merge_vert(void)
{
  zVec3D loop[] = { _vec3D_( 2, 0, 0 ), _vec3D_( 3, 0, 0 ), _vec3D_( 3, 0, 1 ), _vec3D_( 2, 0, 1 ) };
  zVec3D center = _vec3D_( 0, 0, 0 ), axis = _vec3D_( 0, 0, 1 );
  zPH3D torus, soup, ph;
  bool result_exact, result_noise, result_degenerate, result_empty, result_drc;
  int i;

  zPH3DCreateTorus( &torus, loop, 4, 12, &center, &axis );
  /* vertices at exactly the same positions */
  split_faces( &torus, &soup, 0 );
  result_exact = !zPH3DIsClosed( &soup ) && zPH3DMergeVert( &soup, &ph, 0 ) == &ph &&
    zPH3DVertNum(&ph) == zPH3DVertNum(&torus) && zPH3DFaceNum(&ph) == zPH3DFaceNum(&torus) &&
    zPH3DIsClosed( &ph ) && zIsTiny( zPH3DVolume(&ph) - zPH3DVolume(&torus) );
  for( i=0; i<zPH3DFaceNum(&ph); i++ )
    if( !zVec3DEqual( zPH3DFaceNorm(&ph,i), zPH3DFaceNorm(&torus,i) ) ) result_exact = false;
  result_drc = zPH3DMergeVertDRC( &soup, 0 ) == &soup && zPH3DIsClosed( &soup ) &&
    zPH3DVertNum(&soup) == zPH3DVertNum(&ph) && zPH3DFaceNum(&soup) == zPH3DFaceNum(&ph);
  for( i=0; i<zPH3DVertNum(&ph) && result_drc; i++ )
    if( !zVec3DMatch( zPH3DVert(&soup,i), zPH3DVert(&ph,i) ) ) result_drc = false;
  for( i=0; i<3*zPH3DFaceNum(&ph) && result_drc; i++ )
    if( zPH3DFaceVert(&soup,i/3,i%3) - zPH3DVertBuf(&soup) != zPH3DFaceVert(&ph,i/3,i%3) - zPH3DVertBuf(&ph) ) result_drc = false;
  zPH3DDestroy( &ph );
  zPH3DDestroy( &soup );
  /* vertices with noise, which are merged only by a tolerance */
  split_faces( &torus, &soup, 1.0e-6 );
  zPH3DMergeVert( &soup, &ph, 0 );
  result_noise = zPH3DVertNum(&ph) == zPH3DVertNum(&soup);
  zPH3DDestroy( &ph );
  zPH3DMergeVert( &soup, &ph, 1.0e-5 );
  if( zPH3DVertNum(&ph) != zPH3DVertNum(&torus) || !zPH3DIsClosed( &ph ) ||
      !zIsTol( zPH3DVolume(&ph) - zPH3DVolume(&torus), 1.0e-3 ) ) result_noise = false;
  zPH3DDestroy( &ph );
  /* all faces degenerate */
  zPH3DMergeVert( &soup, &ph, 10 );
  result_degenerate = zPH3DVertNum(&ph) == 1 && zPH3DFaceNum(&ph) == 0;
  zPH3DDestroy( &ph );
  zPH3DDestroy( &soup );
  zPH3DDestroy( &torus );
  zPH3DInit( &soup );
  result_empty = zPH3DMergeVert( &soup, &ph, 0 ) == &ph && zPH3DVertNum(&ph) == 0 && zPH3DFaceNum(&ph) == 0 &&
    zPH3DMergeVertDRC( &soup, 0 ) == &soup && zPH3DVertNum(&soup) == 0 && zPH3DFaceNum(&soup) == 0;
  zAssert( zPH3DMergeVert, result_exact );
  zAssert( zPH3DMergeVert (with tolerance), result_noise );
  zAssert( zPH3DMergeVert (degenerate faces), result_degenerate );
  zAssert( zPH3DMergeVert (empty), result_empty );
  zAssert( zPH3DMergeVertDRC, result_drc );
}

/* normal vectors of all faces of a torus must be consistent with the vertices. */
void assert_ph3d_create_torus(void)
{
  zVec3D loop[16], center, axis;
  zPH3D torus;
  zTri3D tri;
  int i;
  bool result;

  for( i=0; i<8; i++ ){ /* a bowl */
    zVec3DCreate( &loop[i], cos(zPI_2*(i+0.5)/8), 0, -sin(zPI_2*(i+0.5)/8) );
    zVec3DMul( &loop[i], 0.9, &loop[15-i] );
  }
  zVec3DZero( &center );
  zVec3DCreate( &axis, 0, 0, 1 );
  zPH3DCreateTorus( &torus, loop, 16, 24, &center, &axis );
  result = zPH3DIsClosed( &torus ) && zPH3DVolume( &torus ) > 0;
  for( i=0; i<zPH3DFaceNum(&torus); i++ ){
    zTri3DCreate( &tri, zPH3DFaceVert(&torus,i,0), zPH3DFaceVert(&torus,i,1), zPH3DFaceVert(&torus,i,2) );
    if( !zVec3DEqual( zTri3DNorm(&tri), zPH3DFaceNorm(&torus,i) ) ) result = false;
  }
  zPH3DDestroy( &torus );
  zAssert( zPH3DCreateTorus, result );
}

/* check if spheres in a list are in a polyhedron within a tolerance and fill it by a specified ratio. */
bool check_fill_sphere(const zPH3D *ph, const zSphere3DList *list, double fillratio, double tol)
{
  zAABox3D box;
  zSphere3DListCell *cp;
  zVec3D p;
  double length;
  int i, n = 0, filled = 0;

  zPH3DAABB( ph, &box );
  length = zMax3( box.max.c.x-box.min.c.x, box.max.c.y-box.min.c.y, box.max.c.z-box.min.c.z );
  zListForEach( list, cp )
    if( zSphere3DRadius(&cp->data) <= 0 ||
        zPH3DSignedDistFromPoint( ph, zSphere3DCenter(&cp->data) ) + zSphere3DRadius(&cp->data) > ( 0.5 * tol + 1.0e-6 ) * length ) return false;
  for( i=0; i<10000; i++ ){
    zVec3DCreate( &p, zRandF(box.min.c.x,box.max.c.x), zRandF(box.min.c.y,box.max.c.y), zRandF(box.min.c.z,box.max.c.z) );
    if( !zPH3DPointIsInside( ph, &p, zTOL ) ) continue;
    n++;
    zListForEach( list, cp )
      if( zSphere3DPointIsInside( &cp->data, &p, zTOL ) ){
        filled++;
        break;
      }
  }
  return filled > ( fillratio - 0.05 ) * n;
}

/* create a box, an L-shaped prism or a torus in a random frame. */
void create_shape_to_fill(zPH3D *ph, int type, double scale)
{
  const double xy[][2] = { { 0, 0 }, { 2, 0 }, { 2, 1 }, { 1, 1 }, { 1, 3 }, { 0, 3 } };
  zVec3D loop[12], v, axis;
  zBox3D box;
  zFrame3D frame;
  int i;

  switch( type ){
  case 0:
    zBox3DCreateAlign( &box, ZVEC3DZERO, zRandF(1,3), zRandF(1,3), zRandF(1,3) );
    zBox3DToPH( &box, ph );
    break;
  case 1:
    for( i=0; i<6; i++ ) zVec3DCreate( &loop[i], xy[i][0], xy[i][1], 0 );
    zVec3DCreate( &v, 0, 0, 1 );
    zPH3DCreatePrism( ph, loop, 6, &v );
    break;
  default:
    for( i=0; i<12; i++ ) zVec3DCreate( &loop[i], 3+cos(zPIx2*i/12), 0, sin(zPIx2*i/12) );
    zVec3DCreate( &axis, 0, 0, 1 );
    zPH3DCreateTorus( ph, loop, 12, 12, ZVEC3DZERO, &axis );
  }
  zPH3DScaleDRC( ph, scale );
  zFrame3DFromPosZYX( &frame, zRandF(-10,10)*scale, zRandF(-10,10)*scale, zRandF(-10,10)*scale, zRandF(-zPI,zPI), zRandF(-zPI_2,zPI_2), zRandF(-zPI,zPI) );
  zPH3DXform( ph, &frame, ph );
}

void assert_ph3d_fill_sphere(void)
{
  const double scale[] = { 0.001, 1, 1000 };
  zPH3D ph, ph_flip;
  zSphere3DList list, list2;
  zSphere3DListCell *cp1, *cp2;
  int i, n;
  bool result = true, result_inside = true, result_default = true, result_limit = true, result_flip = true;

  zEchoOff();
  for( i=0; i<6; i++ ){
    create_shape_to_fill( &ph, i%3, scale[zRandI(0,2)] );
    n = zPH3DFillSphere( &ph, 0.8, 0.1, &list );
    if( n <= 1 || n != zListSize(&list) || !check_fill_sphere( &ph, &list, 0.8, 0.1 ) ) result = false;
    /* the direction of faces does not matter */
    zPH3DClone( &ph, &ph_flip );
    zPH3DFlipDRC( &ph_flip );
    if( zPH3DFillSphere( &ph_flip, 0.8, 0.1, &list2 ) != n ) result_flip = false;
    zPH3DDestroy( &ph_flip );
    for( cp1=zListTail(&list), cp2=zListTail(&list2); result_flip && cp1!=zListRoot(&list); cp1=zListCellNext(cp1), cp2=zListCellNext(cp2) )
      if( !zVec3DMatch( zSphere3DCenter(&cp1->data), zSphere3DCenter(&cp2->data) ) ||
          zSphere3DRadius(&cp1->data) != zSphere3DRadius(&cp2->data) ) result_flip = false;
    zSphere3DListDestroy( &list );
    zSphere3DListDestroy( &list2 );
    /* spheres completely inside */
    n = zPH3DFillSphere( &ph, 0.6, 0, &list );
    if( n <= 1 || n != zListSize(&list) || !check_fill_sphere( &ph, &list, 0.6, 0 ) ) result_inside = false;
    zSphere3DListDestroy( &list );
    n = zPH3DFillSphereDefault( &ph, &list );
    if( n <= 1 || n != zListSize(&list) ||
        !check_fill_sphere( &ph, &list, n < ZEO_FILL_SPHERE_NUM_MAX ? ZEO_FILL_SPHERE_RATIO_DEFAULT : 0.8, ZEO_FILL_SPHERE_TOL_DEFAULT ) ) result_default = false;
    zSphere3DListDestroy( &list );
    /* unreachable ratio */
    n = zPH3DFillSphere( &ph, 1, 0, &list );
    if( n != ZEO_FILL_SPHERE_NUM_MAX || n != zListSize(&list) || !check_fill_sphere( &ph, &list, 0.6, 0 ) ) result_limit = false;
    zSphere3DListDestroy( &list );
    zPH3DDestroy( &ph );
  }
  zEchoOn();
  zAssert( zPH3DFillSphere, result );
  zAssert( zPH3DFillSphere (flipped faces), result_flip );
  zAssert( zPH3DFillSphere (zero tolerance), result_inside );
  zAssert( zPH3DFillSphere (maximum number), result_limit );
  zAssert( zPH3DFillSphereDefault, result_default );
}

/* an open polyhedron is filled in spite of a warning. */
void assert_ph3d_fill_sphere_open(void)
{
  zPH3D ph;
  zSphere3DList list;
  int n;
  bool result;

  create_shape_to_fill( &ph, 0, 1 );
  zTri3DCopy( zPH3DFace(&ph,0), zPH3DFace(&ph,1) ); /* a face is lost */
  zEchoOff();
  n = zPH3DFillSphere( &ph, 0.6, 0.1, &list );
  zEchoOn();
  result = !zPH3DIsClosed( &ph ) && n > 0 && n == zListSize(&list);
  zSphere3DListDestroy( &list );
  zPH3DDestroy( &ph );
  zAssert( zPH3DFillSphere (open polyhedron), result );
}

void assert_ph3d_fill_sphere_invalid(void)
{
  zPH3D ph;
  zSphere3DList list;
  int i;
  bool result = true;

  create_shape_to_fill( &ph, 0, 1 );
  zEchoOff();
  if( zPH3DFillSphere( &ph, 0, 0.1, &list ) != 0 || !zListIsEmpty(&list) ) result = false;
  if( zPH3DFillSphere( &ph, -1, 0.1, &list ) != 0 || !zListIsEmpty(&list) ) result = false;
  if( zPH3DFillSphere( &ph, 1.1, 0.1, &list ) != 0 || !zListIsEmpty(&list) ) result = false;
  for( i=0; i<zPH3DVertNum(&ph); i++ ) /* flattened */
    zPH3DVert(&ph,i)->c.z = 0;
  if( zPH3DFillSphere( &ph, 0.9, 0.1, &list ) != 0 || !zListIsEmpty(&list) ) result = false;
  zPH3DDestroy( &ph );
  zPH3DInit( &ph );
  if( zPH3DFillSphere( &ph, 0.9, 0.1, &list ) != 0 || !zListIsEmpty(&list) ) result = false;
  zEchoOn();
  zAssert( zPH3DFillSphere (invalid cases), result );
}

int main(int argc, char *argv[])
{
  zRandInit();
  assert_ph3d_create_prism_pyramid();
  assert_ph3d_create_torus();
  assert_ph3d_closestpoint();
  assert_ph3d_closest_nonconvex();
  assert_ph3d_closest_degenerate();
  assert_ph3d_aabb();
  assert_ph3d_is_closed();
  assert_ph3d_merge_vert();
  assert_ph3d_is_convex();
  assert_ph3d_is_convex_plate();
  assert_ph3d_is_convex_degenerate();
  assert_ph3d_volume_barycenter_far();
  assert_ph3d_inertia();
  assert_ph3d_fill_sphere();
  assert_ph3d_fill_sphere_open();
  assert_ph3d_fill_sphere_invalid();
  assert_ph3d_read_ply();
  assert_ph3d_read_stl();
  assert_ph3d_stl_bin();
#ifdef __ZEO_USE_DAE
  assert_ph3d_read_dae();
#endif /* __ZEO_USE_DAE */
  return 0;
}
