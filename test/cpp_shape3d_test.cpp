#include <zeo/zeo.h>
#include <type_traits>

#define SHAPE_NUM 9

/* create shapes of all types */
bool create_shape(zShape3D &shape, int type)
{
  const zVec3D c{ 0.1, 0.2, 0.3 }, c2{ 0.1, 0.2, 1.3 };

  switch( type ){
  case 0: return shape.createBox( c, 1, 2, 3 ) == &shape;
  case 1: return shape.createSphere( c, 1 ) == &shape;
  case 2: return shape.createEllips( c, 1, 2, 3 ) == &shape;
  case 3: return shape.createCylinder( c, c2, 1 ) == &shape;
  case 4: return shape.createCapsule( c, c2, 1 ) == &shape;
  case 5: return shape.createEllipticCylinder( c, c2, 1, 2, zVec3D{ 1, 0, 0 } ) == &shape;
  case 6: return shape.createCone( c, c2, 1 ) == &shape;
  case 7: return shape.createBox( c, 1, 2, 3 ) == &shape && shape.toPH() == &shape;
  case 8:
    if( shape.allocNURBS( 5, 5, 2, 2 ) != &shape ) return false;
    for( int i=0; i<5; i++ )
      for( int j=0; j<5; j++ )
        zNURBS3DCP(zShape3DNURBS(&shape),i,j)->create( i-2, j-2, 0.1*i*j );
    return true;
  default: return false;
  }
}

void assert_class(void)
{
  zAssert( C++::zShape3D (copy/move), !std::is_copy_constructible<zShape3D>::value && !std::is_copy_assignable<zShape3D>::value &&
    std::is_nothrow_move_constructible<zShape3D>::value && std::is_nothrow_move_assignable<zShape3D>::value );

  zShape3D shape;
  zShape3D box( "box" ), unknown( "unknown" );
  zAssert( C++::zShape3D (constructor), !shape.body && !shape.com &&
    box.com == &zeo_shape3d_box_com && box.body && !box.name && !box.optic && !box.texture &&
    !unknown.com && !unknown.body && !unknown.name );
}

void assert_move(void)
{
  zOpticalInfo optic;
  zShape3D src, dest;
  void *body;

  zOpticalInfoInit( &optic );
  src.createSphere( { 1, 2, 3 }, 4 );
  zNameSet( &src, "sphere" );
  zShape3DSetOptic( &src, &optic );
  body = src.body;
  zShape3D moved( std::move( src ) );
  zAssert( C++::zShape3D (move constructor), moved.body == body && moved.com == &zeo_shape3d_sphere_com && moved.optic == &optic &&
    strcmp( zName(&moved), "sphere" ) == 0 && !src.body && !src.com && !src.name && !src.optic );
  dest.createBox( { 0, 0, 0 }, 1, 1, 1 );
  zNameSet( &dest, "box" );
  dest = std::move( moved );
  zAssert( C++::zShape3D (move assignment), dest.body == body && dest.com == &zeo_shape3d_sphere_com &&
    strcmp( zName(&dest), "sphere" ) == 0 && !moved.body && !moved.com && !moved.name );
}

void assert_create(void)
{
  zShape3D shape;
  bool result = true;

  for( int i=0; i<SHAPE_NUM; i++ )
    for( int j=0; j<SHAPE_NUM; j++ )
      if( !create_shape( shape, i ) || !create_shape( shape, j ) || !shape.body ) result = false;
  zAssert( C++::zShape3D (creation over the previous contents), result );

  const zVec3D c{ 0, 0, 0 }, c2{ 0, 0, 1 }, ax{ 1, 0, 0 }, ay{ 0, 1, 0 }, az{ 0, 0, 1 };
  zShape3D a, b;
  zAABox3D aabox;
  zAABox3DCreate( &aabox, -1, -1, -1, 1, 1, 1 );
  result = a.createBox( &c, &ax, &ay, &az, 1, 2, 3 ) && b.createBox( c, ax, ay, az, 1, 2, 3 ) && a.volume() == b.volume() && zEqual( a.volume(), 6, zTOL ) &&
    a.createBox( &aabox ) && b.createBox( aabox ) && a.volume() == b.volume() && zEqual( a.volume(), 8, zTOL ) &&
    a.createEllips( &c, &ax, &ay, &az, 1, 2, 3 ) && b.createEllips( c, ax, ay, az, 1, 2, 3 ) && a.volume() == b.volume() &&
    a.createEllipticCylinder( &c, &c2, 1, 2, &ax ) && b.createEllipticCylinder( c, c2, 1, 2, ax ) && a.volume() == b.volume();
  zAssert( C++::zShape3D (creation by pointers and references), result );

  /* parameters of the shape itself */
  shape.createSphere( { 1, 2, 3 }, 2 );
  result = shape.createBox( zSphere3DCenter(zShape3DSphere(&shape)), 1, 1, 1 ) == &shape && zVec3DDist( zBox3DCenter(zShape3DBox(&shape)), zVec3DCreate(&aabox.min,1,2,3) ) < zTOL;
  zAssert( C++::zShape3D (creation by own parameters), result );

  result = shape.allocPH( 4, 4 ) == &shape && zShape3DVertNum(&shape) == 4 && zShape3DFaceNum(&shape) == 4 && shape.com == &zeo_shape3d_ph_com;
  zAssert( C++::zShape3D::allocPH, result );
  zEchoOff();
  result = shape.allocNURBS( 5, 6, 2, 3 ) == &shape && zNURBS3DCPNum(zShape3DNURBS(&shape),0) == 5 && zNURBS3DCPNum(zShape3DNURBS(&shape),1) == 6 &&
    !shape.allocNURBS( 2, 2, 3, 3 ) && shape.com == &zeo_shape3d_nurbs_com; /* the contents are kept if it fails */
  zEchoOn();
  zAssert( C++::zShape3D::allocNURBS, result );
}

void assert_query_assign(void)
{
  zShape3D shape;

  zNameSet( &shape, "shape" );
  bool result = shape.queryAssign( "box" ) == &shape && shape.com == &zeo_shape3d_box_com &&
    shape.queryAssign( "polyhedron" ) == &shape && shape.com == &zeo_shape3d_ph_com && strcmp( zName(&shape), "shape" ) == 0 &&
    !shape.queryAssign( "unknown" ) && !shape.com && !shape.body;
  zAssert( C++::zShape3D::queryAssign, result );
}

void assert_clone_mirror(void)
{
  zShape3D src, dest;
  zVec3D p{ 3, 4, 5 }, pm{ 3, -4, 5 };
  bool result1 = true, result2 = true;

  for( int i=0; i<SHAPE_NUM; i++ ){
    create_shape( src, i );
    zNameSet( &src, "src" );
    if( src.clone( dest, NULL ) != &dest || src.clone( &dest, NULL ) != &dest || dest.com != src.com || dest.body == src.body ||
        strcmp( zName(&dest), "src" ) != 0 || dest.distanceFromPoint( p ) != src.distanceFromPoint( p ) ) result1 = false;
    if( dest.clone( dest, NULL ) != &dest || dest.com != src.com ) result1 = false;
    if( i == 8 ) continue;
    zNameFree( &dest );
    zNameSet( &dest, "dest" );
    if( src.mirror( dest ) != &dest || src.mirror( &dest, zY ) != &dest || dest.com != src.com || strcmp( zName(&dest), "dest" ) != 0 ||
        !zIsTol( dest.distanceFromPoint( pm ) - src.distanceFromPoint( p ), 1e-9 ) ) result2 = false;
    if( dest.mirror( dest ) != &dest || !zIsTol( dest.distanceFromPoint( p ) - src.distanceFromPoint( p ), 1e-9 ) ) result2 = false;
  }
  zAssert( C++::zShape3D::clone, result1 );
  zAssert( C++::zShape3D::mirror, result2 );
}

void assert_xform(void)
{
  zShape3D src, dest, inv;
  zFrame3D frame;
  zVec3D p{ 3, 4, 5 }, q;
  bool result = true;

  frame.pos.create( 1, 2, 3 );
  zMat3DFromZYX( &frame.att, 0.4, 0.5, 0.6 );
  zXform3D( &frame, &p, &q );
  for( int i=0; i<SHAPE_NUM; i++ ){
    create_shape( src, i );
    src.clone( dest, NULL );
    src.clone( inv, NULL );
    if( src.xform( frame, dest ) != &dest || src.xform( &frame, &dest ) != &dest || dest.xformInv( frame, inv ) != &inv ||
        !zIsTol( dest.distanceFromPoint( q ) - src.distanceFromPoint( p ), 1e-6 ) ||
        !zIsTol( inv.distanceFromPoint( p ) - src.distanceFromPoint( p ), 1e-6 ) ) result = false;
  }
  zAssert( C++::zShape3D::xform + xformInv, result );
}

void assert_const_methods(void)
{
  zShape3D ph;
  zVec3D p{ 3, 0, 0 }, cp;
  zMat3D inertia;
  double d;

  ph.createBox( { 0, 0, 0 }, 2, 2, 2 );
  const zShape3D &box = ph;
  zAssert( C++::zShape3D (const methods), box.closest( p, &cp ) == 2 && cp.c.x == 1 && box.distanceFromPoint( &p ) == 2 &&
    box.signedClosest( { 0.5, 0, 0 }, &cp ) == -0.5 && cp.c.x == 1 && box.signedClosest( &p, &cp ) == 2 &&
    box.signedDistanceFromPoint( { 0, 0, 0 } ) == -1 && box.pointIsInside( { 0, 0, 0 } ) && !box.pointIsInside( p ) && box.volume() == 8 &&
    zVec3DIsTiny( box.barycenter( &cp ) ) && box.inertia( 1, &inertia ) == &inertia && zEqual( box.inertiaMass( 8 ).c.xx, inertia.c.xx, zTOL ) &&
    zEqual( box.baryInertia( 1 ).c.xx, box.baryInertiaMass( 8 ).c.xx, zTOL ) );
  const zVec3D *v = box.contigVert( p, &d );
  zAssert( C++::zShape3D::contigVert, !v && d == HUGE_VAL && ph.toPH() && ( v = box.contigVert( p, &d ) ) && v->c.x == 1 && zEqual( d, sqrt(6), zTOL ) );
}

void assert_empty(void)
{
  const zShape3D shape;
  zVec3D p{ 1, 2, 3 }, cp;
  zMat3D i;

  zAssert( C++::zShape3D (empty shape), shape.closest( p, &cp ) == HUGE_VAL && shape.distanceFromPoint( p ) == HUGE_VAL &&
    shape.signedClosest( p, &cp ) == HUGE_VAL && shape.signedDistanceFromPoint( p ) == HUGE_VAL && !shape.pointIsInside( p ) && !shape.contigVert( p ) &&
    shape.volume() == 0 && !shape.barycenter( &cp ) && !shape.inertia( 1, &i ) && !shape.inertiaMass( 1, &i ) &&
    !shape.baryInertia( 1, &i ) && !shape.baryInertiaMass( 1, &i ) );
}

void assert_file(void)
{
  const char filename[] = "cpp_shape3d_test.ztk";
  zShape3D src, dest;
  bool result = true;

  for( int i=0; i<SHAPE_NUM; i++ ){
    create_shape( src, i );
    zNameSet( &src, "shape" );
    if( !src.writeZTK( filename ) || dest.readZTK( filename ) != &dest || dest.read( filename ) != &dest || dest.com != src.com ||
        strcmp( zName(&dest), "shape" ) != 0 || !zIsTol( dest.distanceFromPoint( { 3, 4, 5 } ) - src.distanceFromPoint( { 3, 4, 5 } ), 1e-6 ) ) result = false;
  }
  remove( filename );
  zAssert( C++::zShape3D::writeZTK + readZTK + read, result );
}

void assert_to_nurbs(void)
{
  zShape3D shape;

  shape.createCapsule( { 0, 0, 0 }, { 0, 0, 1 }, 0.5 );
  zAssert( C++::zShape3D::toNURBS, shape.toNURBS() == &shape && shape.com == &zeo_shape3d_nurbs_com &&
    fabs( shape.signedDistanceFromPoint( { 2, 0, 0.5 } ) - 1.5 ) < 1.0e-9 && shape.toPH() == &shape && shape.com == &zeo_shape3d_ph_com );
}

void assert_multishape_boundingball(void)
{
  zMultiShape3D ms;
  zSphere3D ball, ball2;
  bool result;

  result = ms.allocShapeArray( 1 ) && ms.shape(0)->createBox( { 1, 2, 3 }, 2, 4, 4 ) == ms.shape(0) && ms.boundingball( &ball ) == &ball;
  ball2 = ms.boundingball();
  zAssert( C++::zMultiShape3D::boundingball, result && zIsTol( ball.radius - 3, 1e-6 ) && zIsTol( ball2.radius - 3, 1e-6 ) &&
    zVec3DDist( &ball.center, &ball2.center ) < 1e-6 && zIsTol( ball.center.c.x - 1, 1e-6 ) &&
    zIsTol( ball.center.c.y - 2, 1e-6 ) && zIsTol( ball.center.c.z - 3, 1e-6 ) );
}

void assert_multishape_to_ph(void)
{
  zMultiShape3D ms;
  bool result = true;

  if( !ms.allocShapeArray( 2 ) ) result = false;
  ms.shape(0)->createBox( { 1, 2, 3 }, 2, 4, 4 );
  ms.shape(1)->createSphere( { 0, 0, 0 }, 1 );
  zAssert( C++::zMultiShape3D::toPH, result && ms.toPH() == &ms &&
    ms.shape(0)->com == &zeo_shape3d_ph_com && ms.shape(1)->com == &zeo_shape3d_ph_com && zIsTol( ms.shape(0)->volume() - 32, 1e-9 ) );
}

void assert_multishape_optic(void)
{
  zMultiShape3D ms;
  const zMultiShape3D &c = ms;
  zOpticalInfo oi;
  char name[] = "added";
  bool result = true;

  if( !ms.allocShapeArray( 1 ) || !ms.allocOpticArray( 1 ) || !ms.allocTextureArray( 1 ) ) result = false;
  ms.shape(0)->createSphere( { 0, 0, 0 }, 1 );
  zNameSet( ms.shape(0), "shape" );
  zNameSet( ms.optic(0), "optic" );
  zNameSet( ms.texture(0), "texture" );
  zAssert( C++::zMultiShape3D::findOptic + findTexture + findShape, result &&
    ms.findOptic( "optic" ) == ms.optic(0) && c.findOptic( "optic" ) == c.optic(0) && !c.findOptic( "shape" ) &&
    ms.findTexture( "texture" ) == ms.texture(0) && c.findTexture( "texture" ) == c.texture(0) && !c.findTexture( "shape" ) &&
    ms.findShape( "shape" ) == ms.shape(0) && c.findShape( "shape" ) == c.shape(0) && !c.findShape( "optic" ) );
  if( !ms.setShapeOptic( "shape", "optic" ) || ms.shape(0)->optic != ms.optic(0) ) result = false;
  oi.create( 0.1, 0.2, 0.3, name );
  if( ms.addOptic( oi ) != ms.optic(1) || ms.addOptic( &oi ) != ms.optic(1) || ms.opticNum() != 2 || ms.shape(0)->optic != ms.optic(0) ) result = false;
  if( !ms.setShapeOptic( "shape", "added" ) || ms.shape(0)->optic != ms.optic(1) ) result = false;
  zAssert( C++::zMultiShape3D::addOptic + setShapeOptic, result );
}

void assert_multishape_add(void)
{
  zMultiShape3D ms, sub;
  zShape3D shape;
  zPH3D ph;
  zPH3DList list;
  zOpticalInfo oi;
  char name[] = "optic";
  bool result, result_list = true;

  oi.create( 0.1, 0.2, 0.3, name );
  shape.createBox( { 0, 0, 0 }, 1, 2, 3 );
  zNameSet( &shape, "shape0" );
  shape.optic = &oi;
  result = ms.addShape( shape ) == ms.shape(0) && ms.shape(0)->optic == ms.optic(0) && ms.optic(0) != &oi;
  zNameFree( &shape );
  zNameSet( &shape, "shape1" );
  if( sub.addShape( &shape ) != sub.shape(0) || ms.merge( sub ) != &ms || ms.shapeNum() != 2 || ms.opticNum() != 1 || ms.shape(1)->optic != ms.optic(0) ) result = false;
  zAssert( C++::zMultiShape3D::addShape + merge, result );
  /* L-shaped prism */
  zVec3D bottom[] = { { 0, 0, 0 }, { 2, 0, 0 }, { 2, 1, 0 }, { 1, 1, 0 }, { 1, 3, 0 }, { 0, 3, 0 } };
  zVec3D shift( 0, 0, 1 );
  zPH3DCreatePrism( &ph, bottom, 6, &shift );
  if( !zeo::cc3d::convexDecomp( &ph, &list, 0 ) || zListSize(&list) != 2 ) result_list = false;
  if( ms.addPH3DList( list, "part", ms.optic(0) ) != &ms || ms.shapeNum() != 4 || ms.shape(3)->optic != ms.optic(0) ||
      fabs( ms.shape(2)->volume() + ms.shape(3)->volume() - 4 ) > 1e-9 ) result_list = false;
  /* the previous contents are replaced */
  if( ms.fromPH3DList( list, "shape", ms.optic(0) ) != &ms || ms.shapeNum() != 2 || ms.opticNum() != 1 || !ms.findShape( "shape1" ) ||
      ms.shape(1)->optic != ms.optic(0) || strcmp( zName(ms.optic(0)), "optic" ) != 0 ) result_list = false;
  if( ms.fromPH3DList( &list, "part" ) != &ms || ms.shapeNum() != 2 || ms.opticNum() != 0 || ms.shape(0)->optic ) result_list = false;
  zAssert( C++::zMultiShape3D::addPH3DList + fromPH3DList, result_list );
}

void assert_fill_sphere(void)
{
  zShape3D shape;
  zSphere3DList list;
  int n;
  bool result;

  shape.createCylinder( { 0, 0, -1 }, { 0, 0, 1 }, 0.5 );
  n = shape.fillSphere( list, 0.7, 0.1 );
  result = n > 1 && n == zListSize(&list) && shape.fillSphere( &list, 0.7, 0.1 ) == n && zListSize(&list) == n; /* the output is reused */
  n = shape.fillSphere( list );
  if( n <= 1 || shape.fillSphere( &list ) != n || zListSize(&list) != n ) result = false;
  shape.createSphere( { 1, 2, 3 }, 2 );
  if( shape.fillSphere( list ) != 1 || zListHead(&list)->data.radius != 2 ) result = false;
  zAssert( C++::zShape3D::fillSphere, result );
}

int main(int argc, char *argv[])
{
  assert_class();
  assert_move();
  assert_create();
  assert_query_assign();
  assert_clone_mirror();
  assert_xform();
  assert_const_methods();
  assert_empty();
  assert_file();
  assert_to_nurbs();
  assert_fill_sphere();
  assert_multishape_boundingball();
  assert_multishape_to_ph();
  assert_multishape_optic();
  assert_multishape_add();
  return 0;
}
