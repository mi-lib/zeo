#include <zeo/zeo.h>
#include <type_traits>

#define TEST_FILE "cpp_nurbs3d_test.ztk"

void create_surface(zNURBS3D &nurbs)
{
  nurbs.alloc( 5, 6, 2, 3 );
  for( int i=0; i<nurbs.cpNum(0); i++ )
    for( int j=0; j<nurbs.cpNum(1); j++ ){
      nurbs.setCP( i, j, zVec3D{ (double)i, (double)j, zRandF(-1,1) } );
      nurbs.setWeight( i, j, zRandF(0.5,2) );
    }
}

bool equal(const zNURBS3D &n1, const zNURBS3D &n2)
{
  if( n1.cpNum(0) != n2.cpNum(0) || n1.cpNum(1) != n2.cpNum(1) || n1.order(0) != n2.order(0) || n1.order(1) != n2.order(1) ) return false;
  for( int i=0; i<n1.cpNum(0); i++ )
    for( int j=0; j<n1.cpNum(1); j++ )
      if( zVec3DDist( n1.cp(i,j), n2.cp(i,j) ) > 1.0e-9 || fabs( n1.weight(i,j) - n2.weight(i,j) ) > 1.0e-9 ) return false;
  return true;
}

void assert_class(void)
{
  zNURBS3D src, org;
  create_surface( src );
  src.clone( org );
  zVec3D *cp = src.cp( 0, 0 );
  zNURBS3D moved( std::move( src ) );
  bool result = moved.cp(0,0) == cp && equal( moved, org ) && src.cpNum(0) == 0 && !src.param[0].knot && !src.cpnet.buf;
  zNURBS3D dest;
  create_surface( dest );
  dest = std::move( moved );
  zAssert( C++::zNURBS3D (copy/move), result && dest.cp(0,0) == cp && equal( dest, org ) && moved.cpNum(0) == 0 &&
    !std::is_copy_constructible<zNURBS3D>::value && !std::is_copy_assignable<zNURBS3D>::value &&
    std::is_nothrow_move_constructible<zNURBS3D>::value && std::is_nothrow_move_assignable<zNURBS3D>::value );
}

void assert_create(void)
{
  zNURBS3D src, dest;

  create_surface( src );
  create_surface( src ); /* allocated again */
  zEchoOff();
  bool result = !src.alloc( 2, 2, 3, 3 ) && src.cpNum(0) == 5; /* the contents are kept if it fails */
  zEchoOn();
  zAssert( C++::zNURBS3D::alloc, result );

  result = src.clone( dest ) == &dest && src.clone( &dest ) == &dest && equal( src, dest ) && dest.clone( dest ) == &dest && equal( src, dest );
  zAssert( C++::zNURBS3D::clone, result );

  result = src.mirror( dest, zX ) == &dest && dest.cp(0,0)->e[zX] == -src.cp(4,0)->e[zX] &&
    dest.mirror( dest, zX ) == &dest && equal( src, dest ) && src.mirror( &dest ) == &dest && dest.cp(0,1)->e[zY] == -src.cp(4,1)->e[zY];
  zAssert( C++::zNURBS3D::mirror, result );

  zFrame3D f;
  zFrame3DFromPosZYX( &f, 1, 2, 3, 0.4, 0.5, 0.6 );
  result = src.xform( f, dest ) == &dest && !equal( src, dest ) && dest.xformInv( f, dest ) == &dest && equal( src, dest ) &&
    src.xform( &f, &dest ) == &dest && dest.xformInv( &f, &dest ) == &dest && equal( src, dest );
  zAssert( C++::zNURBS3D::xform + xformInv, result );
}

void assert_property(void)
{
  zNURBS3D surface, curve;

  create_surface( surface );
  surface.setSlice( 10, 20 );
  surface.setKnot( 0, 3, 1.25 );
  surface.knotScale( 1, 2, 4 );
  bool result = surface.order(0) == 2 && surface.order(1) == 3 && surface.knotNum(0) == 8 && surface.knotNum(1) == 10 &&
    surface.slice(0) == 10 && surface.slice(1) == 20 && surface.knot(0,3) == 1.25 &&
    surface.knotS(1) == 2 && surface.knotE(1) == 4 && surface.knotSlice(1,10) == 3;
  surface.knotNormalize( 1 );
  zAssert( C++::zNURBS3D (properties of surface), result && surface.knotS(1) == 0 && surface.knotE(1) == 1 );

  result = curve.alloc( 5, 2 ) == &curve && curve.cpNum() == 5 && curve.cpNum(0) == 1 && curve.order() == 2 && curve.knotNum() == 8;
  for( int j=0; j<5; j++ ) curve.setCP( j, zVec3D{ (double)j, (double)(j*j), 0 } );
  curve.setCP( 4, ZVEC3DX );
  curve.setWeight( 2, 3 );
  curve.setKnot( 3, 1.25 );
  curve.setSlice( 50 );
  result = result && curve.cp(3)->e[zY] == 9 && curve.weight(2) == 3 && curve.weight(1) == 1 && curve.knot(3) == 1.25 && curve.slice() == 50;
  curve.knotNormalize();
  result = result && curve.knotS() == 0 && curve.knotE() == 1;
  curve.knotScale( 1, 3 );
  result = result && curve.knotS() == 1 && curve.knotE() == 3 && curve.knotSlice(25) == 2;
  zVec3D p, t, d{ -2, -9, 0 };
  zVec3DNormalizeDRC( &d, 0 );
  zAssert( C++::zNURBS3D (curve), result && curve.vec( curve.knotS(), &p ) == &p && zVec3DDist( &p, curve.cp(0) ) < zTOL &&
    curve.vecTan( curve.knotE(), &p, &t ) == &p && zVec3DDist( &p, ZVEC3DX ) < zTOL && zVec3DDist( &t, &d ) < 1.0e-9 );
}

void assert_insert_delete_knot(void)
{
  zNURBS3D src, surface, curve;
  int r;

  create_surface( src );
  src.clone( surface );
  bool result = ( r = surface.insertKnot( 0, surface.knotSlice(0,0) + 0.4 ) ) > 0 && surface.cpNum(0) == src.cpNum(0) + 1 && surface.cpNum(1) == src.cpNum(1) &&
    surface.deleteKnot( 0, r, 1.0e-9 ) && equal( src, surface );
  zAssert( C++::zNURBS3D::insertKnot + deleteKnot (surface), result );

  curve.alloc( 5, 2 );
  for( int j=0; j<5; j++ ) curve.setCP( j, zVec3D{ (double)j, (double)(j*j), 0 } );
  result = ( r = curve.insertKnot( curve.knotS() + 0.4 ) ) > 0 && curve.cpNum() == 6 && curve.knotNum() == 9 &&
    curve.deleteKnot( r, 1.0e-9 ) && curve.cpNum() == 5 && fabs( curve.cp(2)->e[zY] - 4 ) < 1.0e-9;
  zAssert( C++::zNURBS3D::insertKnot + deleteKnot (curve), result );
}

void assert_geometry(void)
{
  zNURBS3D nurbs;
  zSphere3D sphere;
  const zVec3D center{ 1, 2, 3 }, in{ 1.5, 2, 3 }, out{ 4, 2, 3 }, cp_ans{ 2, 2, 3 };
  zVec3D p, q, n, t1, t2, cp;
  double u, v;

  zSphere3DCreate( &sphere, &center, 1, 0 );
  zSphere3DToNURBS( &sphere, &nurbs );
  zAssert( C++::zNURBS3D::vec, nurbs.vec( 0.1, 0.3, &p ) == &p && fabs( zVec3DDist( &p, &center ) - 1 ) < 1.0e-9 );
  bool result = nurbs.vecTSpace( 0.1, 0.3, &q, &n, &t1, &t2 ) == &q && zVec3DDist( &p, &q ) < 1.0e-9;
  zVec3DSub( &p, &center, &q );
  result = result && zVec3DDist( &n, &q ) < 1.0e-9;
  result = result && nurbs.vecNorm( 0.1, 0.3, &p, &q ) == &p && zVec3DDist( &n, &q ) < zTOL;
  result = result && nurbs.vecTan( 0.1, 0.3, &p, &q, &cp ) == &p && zVec3DDist( &t1, &q ) < zTOL && zVec3DDist( &t2, &cp ) < zTOL;
  zAssert( C++::zNURBS3D::vecTSpace + vecNorm + vecTan, result );
  result = fabs( nurbs.closest( out, &cp, &u, &v ) - 2 ) < 1.0e-6 && zVec3DDist( &cp, &cp_ans ) < 1.0e-6 &&
    nurbs.vec( u, v, &p ) && zVec3DDist( &p, &cp ) < zTOL && fabs( nurbs.closest( &out, &cp ) - 2 ) < 1.0e-6 &&
    nurbs.signedClosest( in, &cp ) == nurbs.closest( in, &p ) && nurbs.signedClosest( &in, &cp, &u, &v ) > 0 && zVec3DEqual( &cp, &p );
  zAssert( C++::zNURBS3D::closest + signedClosest, result );
  zAssert( C++::zNURBS3D (distance), fabs( nurbs.distanceFromPoint( in ) - 0.5 ) < 1.0e-6 && nurbs.distanceFromPoint( &in ) == nurbs.distanceFromPoint( in ) &&
    fabs( nurbs.signedDistanceFromPoint( in ) + 0.5 ) < 1.0e-6 && nurbs.signedDistanceFromPoint( &out ) > 0 &&
    nurbs.pointIsInside( in ) && !nurbs.pointIsInside( &out ) && nurbs.pointIsInside( out, 2.1 ) );
  zPH3D ph;
  nurbs.setSlice( 40, 20 );
  result = nurbs.toPH( &ph ) == &ph && nurbs.toPH( &ph ) == &ph; /* the previous polyhedron is destroyed */
  zAssert( C++::zNURBS3D::toPH, result && fabs( zPH3DVolume(&ph) / zSphere3DVolume(&sphere) - 1 ) < 0.03 );
}

void assert_revolution(void)
{
  const double r[] = { 1, 2 }, z[] = { 0, 3 }, knot[] = { 0, 0, 1, 1 };
  const zVec3D c{ 0, 0, 1 }, ax{ 1, 0, 0 }, ay{ 0, 2, 0 }, az{ 0, 0, 1 }, ans{ 0, 3, 2.5 }; /* an elliptic truncated cone */
  zNURBS3D nurbs;
  zVec3D p, n;

  bool result = nurbs.createRevolution( c, ax, ay, az, r, z, NULL, 2, 1, knot ) == &nurbs &&
    nurbs.vecNorm( 0.25, 0.5, &p, &n ) == &p && zVec3DDist( &p, &ans ) < zTOL && n.c.y > 0;
  zNURBS3D uniform;
  result = result && uniform.createRevolution( &c, &ax, &ay, &az, r, z, NULL, 2, 1 ) == &uniform && equal( nurbs, uniform );
  zEchoOff();
  result = result && !uniform.createRevolution( c, ax, ay, az, r, z, NULL, 2, 2 ) && equal( nurbs, uniform );
  zEchoOn();
  zAssert( C++::zNURBS3D::createRevolution, result );
}

void assert_torus(void)
{
  zNURBS3D nurbs;

  create_surface( nurbs );
  bool result = nurbs.createTorus( ZVEC3DZERO, ZVEC3DX, ZVEC3DY, ZVEC3DZ, 2, 0.5 ) == &nurbs && fabs( nurbs.signedDistanceFromPoint( { 0, 3, 0 } ) - 0.5 ) < 1.0e-9;
  zAssert( C++::zNURBS3D::createTorus, result && nurbs.createTorus( { 0, 0, 1 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, 2, 0.5 ) == &nurbs &&
    fabs( nurbs.signedDistanceFromPoint( { 0, 2, 1.25 } ) + 0.25 ) < 1.0e-9 );
}

void assert_fit(void)
{
  zNURBS3D nurbs, curve;
  zVec3DArray point;
  zVec2DArray param;
  zVec3D p;

  zVec3DArrayAlloc( &point, 100 );
  zVec2DArrayAlloc( &param, 100 );
  for( int i=0; i<10; i++ )
    for( int j=0; j<10; j++ )
      zVec3DCreate( &point.buf[i*10+j], i, j, 0.1*i+0.2*j );
  nurbs.alloc( 5, 6, 2, 3 );
  zAssert( C++::zNURBS3D::chordLengthParam, nurbs.chordLengthParam( point, 10, 10, param ) == &param && nurbs.chordLengthParam( &point, 10, 10, &param ) == &param &&
    param.buf[99].c.x == nurbs.knotE(0) && param.buf[99].c.y == nurbs.knotE(1) );
  bool result = nurbs.fit( point, param ) == 0 && nurbs.vec( param.buf[34].c.x, param.buf[34].c.y, &p ) && zVec3DDist( &p, &point.buf[34] ) < 1.0e-9 &&
    nurbs.fit( &point, &param, ZM_NURBS_FIT_FIX_END ) == 0 && zVec3DMatch( nurbs.cp(4,5), &point.buf[99] );
  curve.alloc( 5, 3 );
  result = result && curve.fit( &point, NULL, ZM_NURBS_FIT_FIX_END | ZM_NURBS_FIT_PARAM ) >= 0 && zVec3DMatch( curve.cp(4), &point.buf[99] );
  zAssert( C++::zNURBS3D::fit, result );
  for( int i=0; i<100; i++ )
    zVec3DCreatePolar( &point.buf[i], 2, 2.4*i, zPI*(i+0.5)/100 );
  zNURBS3DFitter fitter;
  result = nurbs.alloc( 8, 7, 3, 3 ) && nurbs.fitClosed( point ) >= 0 && nurbs.alloc( 8, 7, 3, 3 ) && nurbs.fitClosed( &point, ZM_NURBS_FIT_KNOT ) >= 0;
  zAssert( C++::zNURBS3D::fitClosed, result && zVec3DMatch( nurbs.cp(0,0), nurbs.cp(2,0) ) );
  zNURBS3DFitterSetRegCoeff( &fitter, 1.0e-2 );
  result = nurbs.alloc( 8, 7, 3, 3 ) && fitter.solveClosed( nurbs, point ) >= 0 && nurbs.alloc( 8, 7, 3, 3 ) && fitter.solveClosed( &nurbs, &point ) >= 0 &&
    fitter.solve( nurbs, point, param ) == 0 && fitter.solve( &nurbs, &point, &param ) == 0 && fitter.init() == &fitter && fitter.reg_coeff < 0;
  zAssert( C++::zNURBS3DFitter, result );
  for( int i=0; i<100; i++ )
    zVec3DCreate( &point.buf[i], 0.1*(i%10), 0.2*(i/10), 0.01*(i%10)*(i/10) );
  result = nurbs.alloc( 6, 5, 3, 3 ) && nurbs.fitOpen( point ) >= 0 && nurbs.fitOpen( &point, ZM_NURBS_FIT_KNOT ) >= 0 &&
    fitter.solveOpen( nurbs, point ) >= 0 && fitter.solveOpen( &nurbs, &point ) >= 0;
  zAssert( C++::zNURBS3D::fitOpen + zNURBS3DFitter::solveOpen, result && nurbs.distanceFromPoint( &point.buf[55] ) < 0.01 );
  zVec3DArrayFree( &point );
  zVec2DArrayFree( &param );
}

void assert_ztk(void)
{
  zNURBS3D src, dest;
  ZTK ztk;
  FILE *fp;

  create_surface( src );
  create_surface( dest );
  fp = fopen( TEST_FILE, "w" );
  fprintf( fp, "[nurbs]\n" );
  src.fprintZTK( fp );
  fclose( fp );
  ZTKInit( &ztk );
  ZTKParse( &ztk, TEST_FILE );
  ZTKTagRewind( &ztk );
  zAssert( C++::zNURBS3D::fprintZTK + fromZTK, dest.fromZTK( &ztk ) == &dest && equal( src, dest ) );
  ZTKDestroy( &ztk );
  remove( TEST_FILE );
}

void assert_empty(void)
{
  const zNURBS3D nurbs;
  const zVec3D p{ 0, 0, 0 };
  zVec3D cp;

  zAssert( C++::zNURBS3D (empty), nurbs.cpNum(0) == 0 && nurbs.cpNum() == 0 && !nurbs.vec( 0, 0, &cp ) && nurbs.closest( p, &cp ) == HUGE_VAL && !nurbs.pointIsInside( p ) );
}

int main(void)
{
  zRandInit();
  assert_class();
  assert_create();
  assert_property();
  assert_insert_delete_knot();
  assert_geometry();
  assert_revolution();
  assert_torus();
  assert_fit();
  assert_ztk();
  assert_empty();
  return 0;
}
