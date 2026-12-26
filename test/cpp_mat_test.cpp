#include <zeo/zeo.h>

#define N 100

zVec3D rand_vec3d(double r = 10){ return zVec3D( zRandF(-r,r), zRandF(-r,r), zRandF(-r,r) ); }
zVec6D rand_vec6d(){ zVec6D v; return v.create( rand_vec3d(), rand_vec3d() ); }
zMat3D rand_mat3d(){ return zMat3D( rand_vec3d(), rand_vec3d(), rand_vec3d() ); }
zMat6D rand_mat6d(){ return zMat6D( rand_mat3d(), rand_mat3d(), rand_mat3d(), rand_mat3d() ); }

bool mat6d_is_equal(const zMat6D &m1, const zMat6D &m2, double tol = 1.0e-9)
{
  for( int i=0; i<4; i++ )
    if( !( m1.m[i] - m2.m[i] ).isTol( tol ) ) return false;
  return true;
}

void assert_mat2d()
{
  const double tol = 1.0e-9;
  bool result = true;

  for( int i=0; i<N; i++ ){
    const zMat2D m1( zRandF(1,10), zRandF(-1,1), zRandF(-1,1), zRandF(1.1,10) ), m2( zRandF(-10,10), zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
    const double a1 = zRandF(-1,1), a2 = zRandF(-1,1);
    zMat2D m = m1;
    if( !( m1 * m1.inv() - zMat2D::zmat2Dident ).isTol( tol ) || !( m1.adj() - m1.inv() * m1.det() ).isTol( tol ) ||
        !( m.cat( 2, m2 ) - m1 - m2 * 2 ).isTol( tol ) ) result = false;
    m = m2;
    if( !m.transposeDirect().isEqual( m2.transpose() ) ) result = false;
    zMat2D r1, r2;
    r1.createAngle( a1 );
    r2.createAngle( a2 );
    if( !zIsTol( r1.angle() - a1, tol ) || !zIsTol( r1.error( r2 ) - ( a1 - a2 ), tol ) || !zIsTol( r1.rot( a2 ).angle() - ( a1 + a2 ), tol ) ) result = false;
  }
  zAssert( C++::zMat2D (additional methods), result );
}

void assert_mat3d()
{
  const double tol = 1.0e-8;
  bool result_arith = true, result_mul = true, result_att = true, result_eig = true, result_svd = true;

  for( int i=0; i<N; i++ ){
    const zMat3D m1 = rand_mat3d(), m2 = rand_mat3d();
    const zVec3D v1 = rand_vec3d(), v2 = rand_vec3d(), aa1 = rand_vec3d( 1 ), aa2 = rand_vec3d( 1 );
    const zVec6D v6 = rand_vec6d();
    zMat3D m = m1, u, w;
    zVec3D v, sv;

    if( !( m.cat( 2, m2 ) - m1 - m2 * 2 ).isTol( tol ) ) result_arith = false;
    m = m1;
    if( !( m.addDyad( v1, v2 ) * aa1 - m1 * aa1 - v1 * v2.innerProd( aa1 ) ).isTol( tol ) || !( m.subDyad( v1, v2 ) - m1 ).isTol( tol ) ) result_arith = false;
    if( m.isSymmetric() || !m.symmetrize().isSymmetric() || !( m - ( m1 + m1.transpose() ) / 2 ).isTol( tol ) ) result_arith = false;
    if( !( m1 * m1.adj() - zMat3D::zmat3Dident * m1.det() ).isTol( 1.0e-6 ) ) result_arith = false;

    const zVec6D mv = m1.mulT( v6 );
    if( !( mv.lin() - m1.transpose() * v6.lin() ).isTol( tol ) || !( mv.ang() - m1.transpose() * v6.ang() ).isTol( tol ) ) result_mul = false;

    zMat3D r1, r2;
    r1.createFromAA( aa1 );
    r2.createFromAA( aa2 );
    if( !r1.isOrthonormal() || !r1.isRightHand() || ( -r1 ).isRightHand() || m1.isOrthonormal() ) result_att = false;
    if( !( r1.toAA() - aa1 ).isTol( tol ) || !( m.createFromAA( r1.error( r2 ) ) * r2 - r1 ).isTol( tol ) ) result_att = false;
    v = r1.toZYX();
    if( !( m.createFromZYX( v.e[0], v.e[1], v.e[2] ) - r1 ).isTol( tol ) ) result_att = false;
    v = r1.toZYZ();
    if( !( m.createFromZYZ( v.e[0], v.e[1], v.e[2] ) - r1 ).isTol( tol ) ) result_att = false;
    m = r1;
    if( !( m.rotCat( aa2, 0.5 ) - u.createFromAA( aa2 * 0.5 ) * r1 ).isTol( tol ) ) result_att = false;

    const zMat3D s = m1.mulT( m1 ); /* symmetric positive-definite */
    if( !s.symEig( v, u ) ) result_eig = false;
    for( int j=0; j<3; j++ )
      if( !( s * u.vec( (zAxis)j ) - u.vec( (zAxis)j ) * v.e[j] ).isTol( 1.0e-7 ) ) result_eig = false;
    if( !( s * s.symEigMin() - s.symEigMin() * zMin3( v.e[0], v.e[1], v.e[2] ) ).isTol( 1.0e-7 ) ) result_eig = false;
    const zMat3D d( 5, 1, 0, 1, 3, 0.5, 0, 0.5, 1 );
    if( !d.symEig( v, u ) || !zIsTol( d.eigPower( sv ) - zMax3( v.e[0], v.e[1], v.e[2] ), 1.0e-6 ) ||
        !zIsTol( d.eigPowerInv( sv ) - zMin3( v.e[0], v.e[1], v.e[2] ), 1.0e-6 ) ) result_eig = false;

    if( m1.svd( u, sv, w ) != 3 || !( u * zMat3D( sv.e[0], 0, 0, 0, sv.e[1], 0, 0, 0, sv.e[2] ) * w.transpose() - m1 ).isTol( 1.0e-7 ) ) result_svd = false;
  }
  zAssert( C++::zMat3D (arithmetics), result_arith );
  zAssert( C++::zMat3D (multiplication of the transpose to zVec6D), result_mul );
  zAssert( C++::zMat3D (attitude), result_att );
  zAssert( C++::zMat3D (eigenvalues), result_eig );
  zAssert( C++::zMat3D (singular value decomposition), result_svd );
}

void assert_mat6d()
{
  bool result_create = true, result_arith = true, result_mul = true;
  const zMat6D z;

  for( int i=0; i<4; i++ )
    if( !z.m[i].isTol( 0 ) ) result_create = false;
  for( int i=0; i<N; i++ ){
    const zMat3D m3 = rand_mat3d();
    const zMat6D m1 = rand_mat6d(), m2 = rand_mat6d();
    const zVec6D v1 = rand_vec6d(), v2 = rand_vec6d(), v3 = rand_vec6d();
    const double k = zRandF(1,10);
    zMat6D m( m1 ), n;

    n = m1;
    if( !mat6d_is_equal( m, m1, 0 ) || !mat6d_is_equal( n, m1, 0 ) || &n.putMat3D( 0, 1, m3 ) != &n ||
        !n.mat3D( 0, 1 ).isEqual( m3 ) || !n.mat3D( 1, 0 ).isEqual( m1.mat3D( 1, 0 ) ) ) result_create = false;
    /* the constructor arranges blocks in the row-major order */
    const zMat6D b( zMat3D::zmat3Dzero, m3, zMat3D::zmat3Dzero, zMat3D::zmat3Dzero );
    if( !( ( b * v1 ).lin() - m3 * v1.ang() ).isTol( 1.0e-9 ) || !( b * v1 ).ang().isTol( 0 ) ) result_create = false;

    m.add( m2 ).mul( k ).sub( m1 ).div( k );
    if( !mat6d_is_equal( m, ( ( m1 + m2 ) * k - m1 ) / k ) ) result_arith = false;
    m = m1; m += m2; m *= k; m -= m1; m /= k;
    if( !mat6d_is_equal( m, ( k * ( m1 + m2 ) - m1 ) / k ) ) result_arith = false;
    if( !( n.createDyad( v1, v2 ) * v3 - v1 * v2.innerProd( v3 ) ).isTol( 1.0e-7 ) ) result_arith = false;

    const zVec6D mv = m1 * v1, tv = m1.mulT( v1 );
    for( int j=0; j<6; j++ )
      if( !zIsTol( mv.e[j] - m1.row( j ).innerProd( v1 ), 1.0e-9 ) || !zIsTol( tv.e[j] - m1.col( j ).innerProd( v1 ), 1.0e-9 ) ) result_mul = false;
    if( !( ( m1 * m2 ) * v1 - m1 * ( m2 * v1 ) ).isTol( 1.0e-7 ) || !mat6d_is_equal( m1.mulT( m2 ), m1.transpose() * m2 ) ) result_mul = false;
  }
  zAssert( C++::zMat6D (creation and copy), result_create );
  zAssert( C++::zMat6D (arithmetics), result_arith );
  zAssert( C++::zMat6D (multiplication), result_mul );
}

void assert_ep()
{
  const double tol = 1.0e-8;
  bool result = true;

  for( int i=0; i<N; i++ ){
    const zVec3D aa1 = rand_vec3d( 1 ), aa2 = rand_vec3d( 1 ), v = rand_vec3d();
    zEP ep1, ep2, ep;
    ep1.fromAA( aa1 );
    ep2.fromAA( aa2 );
    const zEP &e1 = ep1;
    if( !( e1.toAA() - aa1 ).isTol( tol ) || !( e1.toMat3D() - zMat3D().createFromAA( aa1 ) ).isTol( tol ) ||
        !( e1.rot( v ) - e1.toMat3D() * v ).isTol( tol ) || !zIsTol( e1.innerProd( e1 ) - zSqr( e1.norm() ), tol ) ) result = false;
    /* the first one is applied prior to the second one */
    if( !( e1.cascade( ep2 ).rot( v ) - ep2.rot( e1.rot( v ) ) ).isTol( tol ) ) result = false;
    if( !( e1.interDiv( ep2, 0 ).toMat3D() - e1.toMat3D() ).isTol( tol ) || !( e1.interDiv( ep2, 1 ).toMat3D() - ep2.toMat3D() ).isTol( tol ) ) result = false;
    ep = ep1; ep += ep2; ep *= 2; ep -= ep1;
    for( int j=0; j<4; j++ )
      if( !zIsTol( ep.e[j] - ( ep1.e[j] + 2 * ep2.e[j] ), tol ) ) result = false;
  }
  zAssert( C++::zEP (additional methods), result );
}

void assert_frame()
{
  const double tol = 1.0e-8;
  bool result2 = true, result3 = true, result_view = true;

  for( int i=0; i<N; i++ ){
    const zVec2D p2( zRandF(-10,10), zRandF(-10,10) ), v2( zRandF(-10,10), zRandF(-10,10) );
    const zCoord2D c1( zRandF(-10,10), zRandF(-10,10), zRandF(-3,3) ), c2( zRandF(-10,10), zRandF(-10,10), zRandF(-3,3) );
    zFrame2D f1, f2;
    f1.createAngle( p2, zRandF(-3,3) );
    f2.fromCoord2D( c1 );
    if( !( f1 * ( f1.xform( f2 ) * v2 ) - f2 * v2 ).isTol( tol ) || !( f2.toCoord2D() - c1 ).isTol( tol ) ) result2 = false;
    zCoord2D c = c1;
    if( !c1.isEqual( c ) || !( c.cat( 2, c2 ) - ( c1 + c2 * 2 ) ).isTol( tol ) || !( c1.interDiv( c2, 0.25 ) - ( c1 * 0.75 + c2 * 0.25 ) ).isTol( tol ) ) result2 = false;

    const zVec3D v = rand_vec3d(), eye = rand_vec3d(), center = rand_vec3d();
    zFrame3D g1, g2, g;
    g1.create( rand_vec3d(), zMat3D().createFromAA( rand_vec3d( 1 ) ) );
    g2.create( rand_vec3d(), zMat3D().createFromAA( rand_vec3d( 1 ) ) );
    if( !( g1 * ( g1.xform( g2 ) * v ) - g2 * v ).isTol( tol ) || !( g1.error( g2 ) - ( g1 - g2 ) ).isTol( 0 ) ||
        !( g1.error( g2 ).lin() - ( g1.pos - g2.pos ) ).isTol( tol ) ) result3 = false;

    g = g1;
    if( !( g.translateView( v.c.x, v.c.y, v.c.z ).pos - g1 * v ).isTol( tol ) ) result_view = false;
    g = g1;
    if( !( g.rotateView( 0.5, 0, 0, 1 ).att - g1.att * zMat3D().createFromAA( zVec3D( 0, 0, 0.5 ) ) ).isTol( tol ) ) result_view = false;
    if( !g.lookAtView( eye, center, zVec3D( 0, 0, 1 ) ) || !( g.pos - eye ).isTol( tol ) ||
        !( g.vec( zX ) - ( eye - center ) / eye.dist( center ) ).isTol( tol ) || !g.att.isRightHand() ) result_view = false;
    g.gazeAndRotateView( center, 5, 0.1, 0.2, 0.3 );
    if( !zIsTol( g.pos.dist( center ) - 5, tol ) || !( g.pos - center - g.vec( zX ) * 5 ).isTol( tol ) ) result_view = false;
  }
  zFrame3D g;
  zEchoOff();
  if( g.lookAtView( zVec3D( 1, 2, 3 ), zVec3D( 1, 2, 3 ), zVec3D( 0, 0, 1 ) ) ) result_view = false;
  zEchoOn();
  zAssert( C++::zFrame2D + zCoord2D (additional methods), result2 );
  zAssert( C++::zFrame3D (transformation and error), result3 );
  zAssert( C++::zFrame3D (view), result_view );
}

int main()
{
  zRandInit();
  assert_mat2d();
  assert_mat3d();
  assert_mat6d();
  assert_ep();
  assert_frame();
  return 0;
}
