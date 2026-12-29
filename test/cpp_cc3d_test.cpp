#include <zeo/zeo_shape3d.h>
#include <zeo/zeo_cc3d.h>

#define TOL 1.0e-12

/* a polyhedron of an axis-aligned box */
void box_create(zPH3D &ph, double xmin, double ymin, double zmin, double xmax, double ymax, double zmax)
{
  zShape3D shape;
  zAABox3D box;

  box.create( xmin, ymin, zmin, xmax, ymax, zmax );
  shape.createBox( box );
  shape.toPH();
  ph.destroy();
  zShape3DPH(&shape)->clone( ph );
}

/* an L-shaped non-convex polyhedron with volume 3 */
void lshape_create(zPH3D &ph)
{
  const zVec3D bottom[] = { { 0, 0, 0 }, { 0, 2, 0 }, { 1, 2, 0 }, { 1, 1, 0 }, { 2, 1, 0 }, { 2, 0, 0 } };
  const zVec3D shift( 0, 0, 1 );

  ph.destroy();
  ph.createPrism( bottom, 6, &shift );
  if( ph.volume() < 0 ) ph.flip();
}

bool cc3d_check(zCC3D &cc, double volume)
{
  zPH3D ph;

  if( !cc.check() || !zIsTol( cc.volume() - volume, TOL ) ) return false;
  return cc.toPH3D( &ph ) == &ph && zPH3DIsClosed( &ph ) && zIsTol( ph.volume() - volume, TOL );
}

bool cc3d_is_empty(const zCC3D &cc)
{
  return cc.vertNum() == 0 && cc.faceNum() == 0 && cc.cellNum() == 0;
}

void assert_cc3d_create()
{
  zAABox3D box, degenerate;
  zCC3D empty;
  bool result = false;

  zAssert( C++::zCC3D::zCC3D (empty), cc3d_is_empty( empty ) && empty.volume() == 0 && !empty.cellIsSolid( 0 ) );
  box.create( 0, 0, 0, 1, 2, 3 );
  zCC3D cc( box );
  zAssert( C++::zCC3D::zCC3D (universe), cc.vertNum() == 8 && cc.faceNum() == 6 && cc.cellNum() == 1 &&
    !cc.cellIsSolid( 0 ) && !cc.cellIsSolid( -1 ) && !cc.cellIsSolid( 1 ) && cc.check() );
  try{
    zCC3D invalid( degenerate );
  } catch( const std::invalid_argument & ){
    result = true;
  }
  zAssert( C++::zCC3D::zCC3D (degenerate universe), result );
  zAssert( C++::zCC3D::fromAABox3D, cc.fromAABox3D( box ) == &cc && cc3d_check( cc, 6 ) );
  zAssert( C++::zCC3D::create (universe of itself), cc.create( cc.universe ) == &cc &&
    cc.cellNum() == 1 && !cc.cellIsSolid( 0 ) && zIsTol( cc.universe.max.c.x - 4, TOL ) );
  cc.destroy();
  zAssert( C++::zCC3D::destroy, cc3d_is_empty( cc ) );
}

void assert_cc3d_from_ph3d()
{
  zPH3D box, lshape;
  zCC3D cc;

  box_create( box, 0, 0, 0, 1, 1, 1 );
  lshape_create( lshape );
  zAssert( C++::zCC3D::fromPH3D,
    cc.fromPH3D( box ) == &cc && cc3d_check( cc, 1 ) &&
    cc.fromPH3D( &lshape ) == &cc && cc3d_check( cc, 3 ) );
  zAssert( C++::zCC3D::fromPH3DConvex, cc.fromPH3DConvex( box ) == &cc && cc3d_check( cc, 1 ) );
  zAssert( C++::zCC3D::fromPH3DNonconvex, cc.fromPH3DNonconvex( lshape ) == &cc && cc3d_check( cc, 3 ) );
}

zCC3D cc3d_generate(const zPH3D &ph)
{
  zCC3D cc;
  cc.fromPH3D( ph );
  return cc;
}

void assert_cc3d_move()
{
  zPH3D box1, box2;

  box_create( box1, 0, 0, 0, 1, 1, 1 );
  box_create( box2, 0.5, 0, 0, 10, 1, 1 ); /* out of the universe */
  zCC3D src = cc3d_generate( box1 );
  zCC3D dest( std::move( src ) );
  zAssert( C++::zCC3D::zCC3D (move), cc3d_is_empty( src ) && cc3d_check( dest, 1 ) );
  zAssert( C++::zCC3D (operations after move),
    dest.merge( box2 ) == &dest && cc3d_check( dest, 10 ) &&
    src.fromPH3D( box2 ) == &src && cc3d_check( src, 9.5 ) );
}

void assert_cc3d_operation()
{
  typedef zCC3D *(zCC3D::* operation_t)(const zPH3D &);
  const operation_t merge[] = { &zCC3D::merge, &zCC3D::mergeConvex, &zCC3D::mergeNonconvex };
  const operation_t subtract[] = { &zCC3D::subtract, &zCC3D::subtractConvex, &zCC3D::subtractNonconvex };
  const operation_t intersect[] = { &zCC3D::intersect, &zCC3D::intersectConvex, &zCC3D::intersectNonconvex };
  zPH3D box, lshape;
  zCC3D cc;
  bool result[3] = { true, true, true };

  lshape_create( lshape );
  box_create( box, 0.5, 0.5, 0.25, 1.5, 1.5, 2 ); /* intersection: (1-0.25)*0.75 */
  for( int i=0; i<3; i++ ){
    cc.fromPH3D( lshape );
    if( (cc.*merge[i])( box ) != &cc || !cc3d_check( cc, 3 + 1.75 - 0.5625 ) ) result[0] = false;
    cc.fromPH3D( lshape );
    if( (cc.*subtract[i])( box ) != &cc || !cc3d_check( cc, 3 - 0.5625 ) ) result[1] = false;
    cc.fromPH3D( lshape );
    if( (cc.*intersect[i])( box ) != &cc || !cc3d_check( cc, 0.5625 ) ) result[2] = false;
  }
  zAssert( C++::zCC3D::merge, result[0] );
  zAssert( C++::zCC3D::subtract, result[1] );
  zAssert( C++::zCC3D::intersect, result[2] );
}

void assert_cc3d_cut()
{
  typedef zPH3D *(zCC3D::* cut_t)(const zPH3D &, zPH3D *);
  const cut_t cut[] = { &zCC3D::cut, &zCC3D::cutConvex, &zCC3D::cutNonconvex };
  zPH3D box1, box2, surface;
  zPlane3D plane;
  zVec3D p( 0.25, 0, 0 );
  zCC3D cc;
  bool result = true;

  box_create( box1, 0, 0, 0, 1, 1, 1 );
  box_create( box2, 0.5, -1, -1, 2, 2, 2 );
  for( int i=0; i<3; i++ ){
    cc.fromPH3D( box1 );
    /* the previous result in surface is to be destroyed */
    if( (cc.*cut[i])( box2, &surface ) != &surface || !cc3d_check( cc, 0.5 ) ||
        surface.numFace() == 0 || zPH3DIsClosed( &surface ) ) result = false;
  }
  zAssert( C++::zCC3D::cut, result );
  zPlane3DCreate( &plane, &p, ZVEC3DX );
  zAssert( C++::zCC3D::cutByPlane3D, cc.cutByPlane3D( plane ) == &cc && cc3d_check( cc, 0.25 ) );
}

void assert_cc3d_property()
{
  const zVec3D center_answer( 0.75, 0.5, 0.5 ), norm_answer( -1, 0, 0 );
  zPH3D box1, box2;
  zVec3D center, norm;
  zCC3D cc;

  zAssert( C++::zCC3D::barycenter + areaNormalVec (empty),
    !cc.barycenter( &center ) && !cc.areaNormalVec( &norm ) && zVec3DIsTiny( &center ) && zVec3DIsTiny( &norm ) );
  box_create( box1, 0, 0, 0, 1, 1, 1 );
  box_create( box2, 0.5, -1, -1, 2, 2, 2 );
  cc.fromPH3D( box1 );
  cc.intersect( box2 );
  const zCC3D &ccref = cc;
  zAssert( C++::zCC3D::volume, zIsTol( ccref.volume() - 0.5, TOL ) );
  center = ccref.barycenter();
  norm = ccref.areaNormalVec();
  zAssert( C++::zCC3D::barycenter, zVec3DEqual( &center, &center_answer ) &&
    ccref.barycenter( &center ) == &center && zVec3DEqual( &center, &center_answer ) );
  zAssert( C++::zCC3D::areaNormalVec, zVec3DEqual( &norm, &norm_answer ) &&
    ccref.areaNormalVec( &norm ) == &norm && zVec3DEqual( &norm, &norm_answer ) );
}

void assert_cc3d_convex_decomp()
{
  const zVec3D bottom[] = { { 0, 0, 0 }, { 0, 2, 0 }, { 1, 2, 0 }, { 1, 1, 0 }, { 2, 1, 0 }, { 2, 0, 0 } };
  zPH3D ph;
  zPH3DList list;

  ph.createPrism( bottom, 6, { 0, 0, 1 } );
  if( ph.volume() < 0 ) ph.flip();
  bool result = zeo::cc3d::convexDecomp( &ph, &list, 0 ) && zeo::cc3d::convexDecomp( &ph, &list ) && zListSize(&list) == 2;
  double vol = 0;
  zPH3DListCell *cp;
  zListForEach( &list, cp ){
    if( !cp->data.isConvex() ) result = false;
    vol += cp->data.volume();
  }
  zPH3DList moved( std::move( list ) );
  zAssert( C++::zeo::cc3d::convexDecomp, result && zIsTol( vol - 3, TOL ) && zListIsEmpty(&list) && zListSize(&moved) == 2 );
}

int main(void)
{
  assert_cc3d_create();
  assert_cc3d_from_ph3d();
  assert_cc3d_move();
  assert_cc3d_operation();
  assert_cc3d_cut();
  assert_cc3d_property();
  assert_cc3d_convex_decomp();
  return 0;
}
