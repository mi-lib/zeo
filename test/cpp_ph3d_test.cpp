#include <zeo/zeo.h>

#define TOL 1.0e-9

#define STL_TEST_FILE "cpp_ph3d_test.stl"
#define PLY_TEST_FILE "cpp_ph3d_test_out.ply"
#define ZTK_TEST_FILE "cpp_ph3d_test.ztk"
#define OBJ_TEST_FILE "cpp_ph3d_test.obj"

/* a tetrahedron, the volume of which is 1 */
void tetra_create(zPH3D &ph)
{
  const zVec3D bottom[] = { { 1, 0, 0 }, { 3, 0, 0 }, { 1, 3, 0 } };

  ph.createPyramid( bottom, 3, { 1, 0, 1 } );
  if( ph.volume() < 0 ) ph.flip();
}

bool ph_is_equal(const zPH3D &ph1, const zPH3D &ph2)
{
  if( ph1.numVert() != ph2.numVert() || ph1.numFace() != ph2.numFace() ) return false;
  for( int i=0; i<ph1.numVert(); i++ )
    if( zVec3DDist( ph1.vert(i), ph2.vert(i) ) > TOL ) return false;
  for( int i=0; i<ph2.numFace(); i++ ) /* faces have to refer to vertices of their own polyhedron */
    for( int j=0; j<3; j++ )
      if( ph2.faceVert(i,j) < ph2.vert(0) || ph2.faceVert(i,j) >= ph2.vert(0) + ph2.numVert() ) return false;
  return true;
}

void assert_ph3d_copy(void)
{
  zPH3D src, org, dest;
  zFrame3D frame;
  bool result;

  tetra_create( src );
  tetra_create( org );
  result = src.mirror( dest, zX ) == &dest && zIsTol( dest.aabb().min.c.x + 3, TOL ) &&
    zIsTol( dest.volume() - 1, TOL ) && ph_is_equal( org, src ) && src.mirror( &dest ) == &dest && zIsTol( dest.aabb().min.c.y + 3, TOL ) &&
    dest.mirror( dest ) == &dest && ph_is_equal( org, dest );
  zAssert( C++::zPH3D::mirror, result );
  result = src.scale( dest, 2 ) == &dest && zIsTol( dest.volume() - 8, TOL ) && ph_is_equal( org, src ) &&
    dest.scale( &dest, 0.5 ) == &dest && ph_is_equal( org, dest );
  zAssert( C++::zPH3D::scale, result );
  result = src.flip( dest ) == &dest && zIsTol( dest.volume() + 1, TOL ) && zIsTol( src.volume() - 1, TOL ) &&
    dest.flip( &dest ) == &dest && zIsTol( dest.volume() - 1, TOL );
  zAssert( C++::zPH3D::flip, result );
  zFrame3DFromPosZYX( &frame, 1, 2, 3, 0.4, 0.5, 0.6 );
  result = src.xform( frame, dest ) == &dest && !ph_is_equal( org, dest ) && dest.xformInv( frame, dest ) == &dest && ph_is_equal( org, dest );
  zAssert( C++::zPH3D::xform + xformInv, result );
}

/* the previous contents have to be destroyed */
void assert_ph3d_recreate(void)
{
  const zVec3D loop[] = { { 2, 0, 0 }, { 3, 0, 0 }, { 2, 0, 1 } };
  zPH3D ph, org;
  FILE *fp;
  bool result;

  tetra_create( ph );
  tetra_create( org );
  result = ph.createPrism( loop, 3, { 0, 1, 0 } ) == &ph && ph.numVert() == 6 && zIsTol( fabs( ph.volume() ) - 0.5, TOL ) &&
    ph.createTorus( loop, 3, 8, { 0, 0, 0 }, { 0, 0, 1 } ) == &ph && ph.numVert() == 24 &&
    ph.createLathe( loop, 3, 8, { 0, 0, 0 }, { 0, 0, 1 } ) == &ph && ph.numVert() == 24 &&
    ph.createPyramid( ph.vert(0), 3, { 0, 0, 5 } ) == &ph && ph.numVert() == 4;
  zAssert( C++::zPH3D::create* (created again), result );
  result = ph.alloc( 5, 6 ) == &ph && ph.numVert() == 5 && ph.numFace() == 6 && ph.allocVert( 3 ) && ph.numVert() == 3 &&
    ph.allocFace( 2 ) && ph.numFace() == 2;
  zAssert( C++::zPH3D::alloc + allocVert + allocFace (allocated again), result );

  result = false;
  if( ( fp = fopen( ZTK_TEST_FILE, "wt" ) ) ){
    fprintf( fp, "[zeo::shape]\n" );
    org.fprintZTK( fp );
    fclose( fp );
    ZTK ztk;
    ZTKInit( &ztk );
    ZTKParse( &ztk, ZTK_TEST_FILE );
    result = ph.fromZTK( &ztk ) == &ph && ph.fromZTK( &ztk ) == &ph && ph_is_equal( org, ph );
    ZTKDestroy( &ztk );
    ZTKInit( &ztk );
    if( ph.fromZTK( &ztk ) || !ph_is_equal( org, ph ) ) result = false; /* the contents are kept if it fails */
    ZTKDestroy( &ztk );
    remove( ZTK_TEST_FILE );
  }
  zAssert( C++::zPH3D::fromZTK, result );
}

void assert_ph3d_check(void)
{
  const zVec3D bottom[] = { { 0, 0, 0 }, { 0, 2, 0 }, { 1, 2, 0 }, { 1, 1, 0 }, { 2, 1, 0 }, { 2, 0, 0 } };
  zPH3D tetra, lshape, open;

  tetra_create( tetra );
  lshape.createPrism( bottom, 6, { 0, 0, 1 } );
  open.alloc( 3, 1 );
  for( int i=0; i<3; i++ ) *open.vert(i) = *tetra.vert(i);
  open.face(0)->create( open.vert(0), open.vert(1), open.vert(2) );
  zAssert( C++::zPH3D::isClosed + isConvex, tetra.isClosed() && lshape.isClosed() && !open.isClosed() && tetra.isConvex() && !lshape.isConvex() );
}

void assert_ph3d_merge_vert(void)
{
  zPH3D tetra, soup, ph;

  tetra_create( tetra );
  soup.alloc( 12, 4 );
  for( int i=0; i<4; i++ ){
    for( int j=0; j<3; j++ ) *soup.vert(3*i+j) = *tetra.faceVert(i,j);
    soup.face(i)->create( soup.vert(3*i), soup.vert(3*i+1), soup.vert(3*i+2) );
  }
  bool result = soup.mergeVert( &ph ) == &ph && soup.mergeVert( ph ) == &ph && ph.numVert() == 4 && ph.isClosed() &&
    soup.numVert() == 12 && soup.mergeVert() == &soup && ph_is_equal( ph, soup ) && zIsTol( soup.volume() - 1, TOL );
  zAssert( C++::zPH3D::mergeVert, result );
}

void assert_ph3d_file(void)
{
  zPH3D src, dest;
  FILE *fp;
  bool result;

  zPH3DEchoOff();
  tetra_create( src );
  src.writeSTL( STL_TEST_FILE, "tetra" );
  result = dest.readSTL( STL_TEST_FILE ) == &dest && dest.readSTL( STL_TEST_FILE ) == &dest &&
    dest.numVert() == 4 && dest.numFace() == 4 && zIsTol( dest.volume() - 1, TOL ) && dest.isClosed();
  zAssert( C++::zPH3D::readSTL + writeSTL, result );
  result = src.writePLY( PLY_TEST_FILE ) && dest.readPLY( PLY_TEST_FILE ) == &dest && ph_is_equal( src, dest ) &&
    src.writePLYBin( PLY_TEST_FILE ) && dest.readPLY( PLY_TEST_FILE ) == &dest && ph_is_equal( src, dest );
  zAssert( C++::zPH3D::readPLY + writePLY + writePLYBin, result );
  if( ( fp = fopen( OBJ_TEST_FILE, "wt" ) ) ){
    for( int i=0; i<src.numVert(); i++ )
      fprintf( fp, "v %g %g %g\n", src.vert(i)->c.x, src.vert(i)->c.y, src.vert(i)->c.z );
    for( int i=0; i<src.numFace(); i++ )
      fprintf( fp, "f %d %d %d\n", (int)( src.faceVert(i,0) - src.vert(0) ) + 1, (int)( src.faceVert(i,1) - src.vert(0) ) + 1, (int)( src.faceVert(i,2) - src.vert(0) ) + 1 );
    fclose( fp );
  }
  result = dest.readOBJ( OBJ_TEST_FILE ) == &dest && ph_is_equal( src, dest ) && zIsTol( dest.volume() - 1, TOL );
  zAssert( C++::zPH3D::readOBJ, result );
  remove( STL_TEST_FILE );
  remove( PLY_TEST_FILE );
  remove( OBJ_TEST_FILE );
  zEchoOff();
  result = !dest.readSTL( STL_TEST_FILE ) && !dest.readPLY( PLY_TEST_FILE ) && !dest.readOBJ( OBJ_TEST_FILE ) && ph_is_equal( src, dest );
  zEchoOn();
  zAssert( C++::zPH3D (unable to read a file), result );
}

void assert_pg2d_copy(void)
{
  zPG2D src, dest;
  zFrame2D frame;
  bool result;

  src.alloc( 3, 1 );
  src.vert(0)->create( 1, 0 );
  src.vert(1)->create( 3, 0 );
  src.vert(2)->create( 1, 2 );
  src.face(0)->create( src.vert(0), src.vert(1), src.vert(2) );
  result = src.mirror( dest, zX ) == &dest && dest.vert(1)->c.x == -3 && src.vert(1)->c.x == 3 && zIsTol( dest.area() - 2, TOL ) &&
    dest.face(0)->vert(0) == dest.vert(0) && src.mirror( &dest ) == &dest && dest.vert(2)->c.y == -2 &&
    dest.mirror( dest ) == &dest && dest.vert(2)->c.y == 2;
  zAssert( C++::zPG2D::mirror, result );
  result = src.scale( dest, 2 ) == &dest && dest.vert(1)->c.x == 6 && src.vert(1)->c.x == 3 && dest.scale( &dest, 0.5 ) == &dest && dest.vert(1)->c.x == 3;
  zAssert( C++::zPG2D::scale, result );
  zFrame2DIdent( &frame );
  frame.pos.create( 1, 2 );
  result = src.xform( frame, dest ) == &dest && zIsTol( dest.vert(1)->c.x - 4, TOL ) && dest.xformInv( frame, dest ) == &dest && zIsTol( dest.vert(1)->c.x - 3, TOL );
  zAssert( C++::zPG2D::xform + xformInv, result );
}

/* the previous contents have to be destroyed */
void assert_pg2d_alloc(void)
{
  zPG2D pg;

  zAssert( C++::zPG2D::alloc + allocVert + allocFace (allocated again),
    pg.alloc( 3, 1 ) == &pg && pg.alloc( 5, 3 ) == &pg && pg.numVert() == 5 && pg.numFace() == 3 &&
    pg.allocVert( 4 ) && pg.numVert() == 4 && pg.allocFace( 2 ) && pg.numFace() == 2 );
}

void assert_sphere3d_fit(void)
{
  zVec3DData data;
  zVec3D v;
  zSphere3D sphere;
  bool result;

  data.initList();
  for( int i=0; i<100; i++ ){
    v.createPolar( 2, zRandF(0,zPI), zRandF(-zPI,zPI) );
    v += zVec3D( 1, 2, 3 );
    data.add( v );
  }
  result = sphere.fit( data ) == &sphere && zIsTol( sphere.radius - 2, 1e-6 ) && zIsTol( sphere.center.c.x - 1, 1e-6 ) &&
    zIsTol( sphere.center.c.y - 2, 1e-6 ) && zIsTol( sphere.center.c.z - 3, 1e-6 ) && sphere.fit( &data ) == &sphere;
  zAssert( C++::zSphere3D::fit, result );
}

void assert_ph3d_fill_sphere(void)
{
  zPH3D ph;
  zSphere3DList list;
  int n;
  bool result;

  tetra_create( ph );
  n = ph.fillSphere( list, 0.7, 0.1 );
  result = n > 1 && n == zListSize(&list);
  if( ph.fillSphere( &list, 0.7, 0.1 ) != n || zListSize(&list) != n ) result = false; /* the output is reused */
  list.destroy();
  n = zPH3DFillSphereDefault( &ph, &list );
  if( ph.fillSphere( &list ) != n || ph.fillSphere( list ) != n || zListSize(&list) != n ) result = false;
  zAssert( C++::zPH3D::fillSphere, result );
}

int main(void)
{
  zRandInit();
  assert_ph3d_copy();
  assert_ph3d_recreate();
  assert_ph3d_check();
  assert_ph3d_merge_vert();
  assert_ph3d_file();
  assert_ph3d_fill_sphere();
  assert_pg2d_alloc();
  assert_pg2d_copy();
  assert_sphere3d_fit();
  return 0;
}
