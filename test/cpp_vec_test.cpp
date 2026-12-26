#include <zeo/zeo.h>

#define N 100

zVec2D rand_vec2d(){ return zVec2D( zRandF(-10,10), zRandF(-10,10) ); }
zVec3D rand_vec3d(){ return zVec3D( zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) ); }
zVec6D rand_vec6d(){ return zVec6D( zRandF(-10,10), zRandF(-10,10), zRandF(-10,10), zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) ); }

void assert_vec2d()
{
  const double tol = 1.0e-9;
  bool result_prod = true, result_dist = true, result_rot = true;

  for( int i=0; i<N; i++ ){
    const zVec2D v1 = rand_vec2d(), v2 = rand_vec2d();
    const double angle = zRandF(-zPI,zPI), ratio = zRandF(0,1);
    zVec2D v = v1;
    if( !zIsTol( v1.innerProd( v2 ) - ( v1.c.x*v2.c.x + v1.c.y*v2.c.y ), tol ) ||
        !zIsTol( v1.outerProd( v2 ) - ( v1.c.x*v2.c.y - v1.c.y*v2.c.x ), tol ) ||
        !zIsTol( v1.norm() * v2.norm() * cos( v1.angle( v2 ) ) - v1.innerProd( v2 ), tol ) ||
        !zIsTol( ( v1 - v1.proj( v2 ) ).innerProd( v2 ), tol ) || !zIsTol( v1.proj( v2 ).outerProd( v2 ), tol ) ) result_prod = false;
    if( !zIsTol( v1.dist( v2 ) - ( v1 - v2 ).norm(), tol ) || !zIsTol( v1.sqrDist( v2 ) - ( v1 - v2 ).sqrNorm(), tol ) ||
        !( v1.mid( v2 ) - ( v1 + v2 ) / 2 ).isTol( tol ) ||
        !( v1.interDiv( v2, ratio ) - ( v1 * (1-ratio) + v2 * ratio ) ).isTol( tol ) ) result_dist = false;
    if( &v.rot( angle ) != &v || !( v - zVec2D( cos(angle)*v1.c.x-sin(angle)*v1.c.y, sin(angle)*v1.c.x+cos(angle)*v1.c.y ) ).isTol( tol ) ) result_rot = false;
    v = v1;
    if( !( v.rot90CCW() - zVec2D( -v1.c.y, v1.c.x ) ).isTol( tol ) || !( v.rot90CW() - v1 ).isTol( tol ) ||
        !( v.rot90CW() - zVec2D( v1.c.y, -v1.c.x ) ).isTol( tol ) ) result_rot = false;
  }
  zAssert( C++::zVec2D (products, angle and projection), result_prod );
  zAssert( C++::zVec2D (distance and division), result_dist );
  zAssert( C++::zVec2D (rotation), result_rot );
}

void assert_vec3d()
{
  const double tol = 1.0e-8;
  bool result_prod = true, result_dist = true, result_ortho = true, result_rot = true;

  for( int i=0; i<N; i++ ){
    const zVec3D v1 = rand_vec3d(), v2 = rand_vec3d(), v3 = rand_vec3d();
    const double ratio = zRandF(0,1);
    const zVec3D v12 = v1.outerProd( v2 );
    zVec3D v, w;
    if( !zIsTol( v1.innerProd( v2 ) - ( v1.c.x*v2.c.x + v1.c.y*v2.c.y + v1.c.z*v2.c.z ), tol ) ||
        !( v12 - zVec3D( v1.c.y*v2.c.z-v1.c.z*v2.c.y, v1.c.z*v2.c.x-v1.c.x*v2.c.z, v1.c.x*v2.c.y-v1.c.y*v2.c.x ) ).isTol( tol ) ||
        !zIsTol( v1.outerProdNorm( v2 ) - v12.norm(), tol ) ||
        !zIsTol( v1.grassmannProd( v2, v3 ) - v1.innerProd( v2.outerProd( v3 ) ), 1.0e-7 ) ||
        !( v1.tripleProd( v2, v3 ) - v1.outerProd( v2.outerProd( v3 ) ) ).isTol( 1.0e-7 ) ) result_prod = false;
    if( !zIsTol( v1.norm() * v2.norm() * cos( v1.angle( v2 ) ) - v1.innerProd( v2 ), tol ) ||
        !zIsTol( v1.angle( v2, v12 ) + v2.angle( v1, v12 ), tol ) || v1.angle( v2, v12 ) < 0 ) result_prod = false;
    if( !zIsTol( v1.dist( v2 ) - ( v1 - v2 ).norm(), tol ) || !zIsTol( v1.sqrDist( v2 ) - ( v1 - v2 ).sqrNorm(), tol ) ||
        !( v1.mid( v2 ) - ( v1 + v2 ) / 2 ).isTol( tol ) ||
        !( v1.interDiv( v2, ratio ) - ( v1 * (1-ratio) + v2 * ratio ) ).isTol( tol ) ) result_dist = false;
    if( !( v1.proj( v2 ) + v1.orthogonalize( v2 ) - v1 ).isTol( tol ) || !zIsTol( v1.orthogonalize( v2 ).innerProd( v2 ), tol ) ||
        !zIsTol( v1.orthonormal().innerProd( v1 ), tol ) || !zIsTol( v1.orthonormal().norm() - 1, tol ) ||
        !v1.orthoSpace( v, w ) || !zIsTol( v.innerProd( w ), tol ) || !zIsTol( v.innerProd( v1 ), tol ) || !zIsTol( w.innerProd( v1 ), tol ) ) result_ortho = false;
    v = v1;
    if( &v.rot( v3 ) != &v || !( v - zMat3D().createFromAA( v3 ) * v1 ).isTol( tol ) ) result_rot = false;
  }
  zAssert( C++::zVec3D (products and angle), result_prod );
  zAssert( C++::zVec3D (distance and division), result_dist );
  zAssert( C++::zVec3D (projection and orthogonalization), result_ortho );
  zAssert( C++::zVec3D (rotation), result_rot );
}

void assert_vec6d()
{
  const double tol = 1.0e-9;
  bool result_arith = true, result_part = true, result_shift = true;

  for( int i=0; i<N; i++ ){
    const zVec6D v1 = rand_vec6d(), v2 = rand_vec6d();
    const zVec3D p = rand_vec3d();
    const double k = zRandF(1,10);
    zVec6D v = v1;
    /* chained operations are applied to the original vector */
    v.add( v2 ).mul( k ).sub( v1 ).rev().div( k );
    if( !( v - ( v1 - ( v1 + v2 ) * k ) / k ).isTol( tol ) ) result_arith = false;
    v = v1; v += v2; v *= k; v -= v1; v /= k;
    if( !( v - ( ( v1 + v2 ) * k - v1 ) / k ).isTol( tol ) ) result_arith = false;
    v = v1;
    if( !( v.cat( k, v2 ) - ( v1 + v2 * k ) ).isTol( tol ) ) result_arith = false;
    if( !zIsTol( v1.innerProd( v2 ) - v1.lin().innerProd( v2.lin() ) - v1.ang().innerProd( v2.ang() ), tol ) ) result_part = false;
    v.setLin( v2.lin() ).setAng( v1.ang() );
    v.lin() += p;
    if( !( v.t.lin - v2.t.lin - p ).isTol( tol ) || !v.t.ang.isEqual( v1.t.ang ) ) result_part = false;
    v = v1;
    zVec6D w;
    zVec6DLinShift( &v1, &p, &w );
    if( !v.linShift( p ).isEqual( w ) ) result_shift = false;
    v = v1;
    zVec6DAngShift( &v1, &p, &w );
    if( !v.angShift( p ).isEqual( w ) ) result_shift = false;
  }
  zAssert( C++::zVec6D (arithmetics), result_arith );
  zAssert( C++::zVec6D (linear and angular parts), result_part );
  zAssert( C++::zVec6D (shift), result_shift );
}

/* a.copy( b ) copies a to b, and returns b. */
template<typename T> bool check_copy(const T &src)
{
  const T org = src;
  T dest;
  return &src.copy( dest ) == &dest && memcmp( &dest, &org, sizeof(T) ) == 0 && memcmp( &src, &org, sizeof(T) ) == 0;
}

void assert_copy()
{
  const zVec3D v1 = rand_vec3d(), v2 = rand_vec3d(), v3 = rand_vec3d();
  const zMat3D m( v1, v2, v3 );
  zEP ep;
  zFrame2D f2;
  zFrame3D f3;

  ep.fromAA( v1 );
  f2.createAngle( rand_vec2d(), 1 );
  f3.create( v1, m );
  zAssert( C++::copy (vectors), check_copy( rand_vec2d() ) && check_copy( v1 ) && check_copy( rand_vec6d() ) );
  zAssert( C++::copy (matrices), check_copy( zMat2D( 1, 2, 3, 4 ) ) && check_copy( m ) && check_copy( zMat6D( m, -m, m*2, m*3 ) ) );
  zAssert( C++::copy (Euler parameter and frames), check_copy( ep ) && check_copy( zCoord2D( 1, 2, 3 ) ) && check_copy( f2 ) && check_copy( f3 ) );
}

int main()
{
  zRandInit();
  assert_vec2d();
  assert_vec3d();
  assert_vec6d();
  assert_copy();
  return 0;
}
