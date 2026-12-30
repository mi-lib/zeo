#include <zeo/zeo.h>

#define TEST_FILE "nurbs3d_test.ztk"

/* create a NURBS surface or curve with random control points and weights */
void create_rand(zNURBS3D *nurbs, int size1, int size2, int order1, int order2)
{
  int i, j;

  zNURBS3DAlloc( nurbs, size1, size2, order1, order2 );
  for( i=0; i<size1; i++ )
    for( j=0; j<size2; j++ ){
      zVec3DCreate( zNURBS3DCP(nurbs,i,j), i+zRandF(-0.3,0.3), j+zRandF(-0.3,0.3), zRandF(-1,1) );
      zNURBS3DSetWeight( nurbs, i, j, zRandF(0.5,2) );
    }
  /* non-uniform knots */
  for( i=order1+1; i<size1; i++ ) zNURBS3DSetKnot( nurbs, 0, i, zNURBS3DKnot(nurbs,0,i) + zRandF(-0.3,0.3) );
  for( i=order2+1; i<size2; i++ ) zNURBS3DSetKnot( nurbs, 1, i, zNURBS3DKnot(nurbs,1,i) + zRandF(-0.3,0.3) );
}

double rand_param(const zNURBS3D *nurbs, int i)
{
  return zRandF( zNURBS3DKnotS(nurbs,i), zNURBS3DKnotE(nurbs,i) );
}

bool nurbs_equal(const zNURBS3D *n1, const zNURBS3D *n2, double tol)
{
  int i, j;

  for( i=0; i<2; i++ ){
    if( zNURBS3DOrder(n1,i) != zNURBS3DOrder(n2,i) || zNURBS3DSlice(n1,i) != zNURBS3DSlice(n2,i) ||
        zNURBS3DCPNum(n1,i) != zNURBS3DCPNum(n2,i) || zNURBS3DKnotNum(n1,i) != zNURBS3DKnotNum(n2,i) ) return false;
    for( j=0; j<zNURBS3DKnotNum(n1,i); j++ )
      if( !zEqual( zNURBS3DKnot(n1,i,j), zNURBS3DKnot(n2,i,j), tol ) ) return false;
  }
  for( i=0; i<zNURBS3DCPNum(n1,0); i++ )
    for( j=0; j<zNURBS3DCPNum(n1,1); j++ )
      if( !zEqual( zNURBS3DWeight(n1,i,j), zNURBS3DWeight(n2,i,j), tol ) ||
          zVec3DDist( zNURBS3DCP(n1,i,j), zNURBS3DCP(n2,i,j) ) > tol ) return false;
  return true;
}

void assert_alloc(void)
{
  zNURBS3D nurbs;
  bool result;

  result = zNURBS3DAlloc( &nurbs, 4, 5, 2, 3 ) && zNURBS3DCPNum(&nurbs,0) == 4 && zNURBS3DCPNum(&nurbs,1) == 5 &&
    zNURBS3DOrder(&nurbs,0) == 2 && zNURBS3DOrder(&nurbs,1) == 3 && zNURBS3DKnotNum(&nurbs,0) == 7 && zNURBS3DKnotNum(&nurbs,1) == 9;
  zNURBS3DDestroy( &nurbs );
  zEchoOff();
  memset( (void *)&nurbs, 0xff, sizeof(zNURBS3D) );
  if( zNURBS3DAlloc( &nurbs, 3, 5, 3, 3 ) ) result = false;
  zNURBS3DDestroy( &nurbs ); /* safe even if it fails to allocate */
  if( zNURBS3DAlloc( &nurbs, 3, 5, 2, -1 ) ) result = false;
  zEchoOn();
  zNURBS3DDestroy( &nurbs );
  zAssert( zNURBS3DAlloc, result );
}

/* derivatives compared with the finite differences */
void assert_tspace(void)
{
  const double h = 1.0e-6;
  zNURBS3D nurbs;
  zVec3D p, q, n, t[2], d1, d2;
  double u, v;
  int i, k;
  bool result = true;

  for( i=0; i<100; i++ ){
    create_rand( &nurbs, 5, 6, 2, 3 );
    u = zLimit( rand_param( &nurbs, 0 ), 2*h, zNURBS3DKnotE(&nurbs,0)-2*h );
    v = zLimit( rand_param( &nurbs, 1 ), 2*h, zNURBS3DKnotE(&nurbs,1)-2*h );
    zNURBS3DVecTSpace( &nurbs, u, v, &p, &n, &t[0], &t[1] );
    if( zVec3DDist( zNURBS3DVec( &nurbs, u, v, &q ), &p ) > zTOL ) result = false;
    for( k=0; k<2; k++ ){
      zNURBS3DVec( &nurbs, k == 0 ? u-h : u, k == 1 ? v-h : v, &d1 );
      zNURBS3DVec( &nurbs, k == 0 ? u+h : u, k == 1 ? v+h : v, &d2 );
      zVec3DSubDRC( &d2, &d1 );
      zVec3DNormalizeDRC( &d2, 0 );
      if( zVec3DDist( &d2, &t[k] ) > 1.0e-4 || fabs( zVec3DInnerProd( &n, &t[k] ) ) > 1.0e-9 ) result = false;
    }
    zNURBS3DDestroy( &nurbs );
  }
  zAssert( zNURBS3DVec + zNURBS3DVecTSpace, result );
}

void assert_clone_xform(void)
{
  zNURBS3D src, dest, other;
  zFrame3D f;
  zVec3D p, q, r;
  double u, v;
  int i, curve;
  bool result_clone = true, result_xform = true, result_mismatch;

  zFrame3DFromPosZYX( &f, 1, 2, 3, 0.4, 0.5, 0.6 );
  for( curve=0; curve<2; curve++ ){
    if( curve ) create_rand( &src, 1, 6, 0, 3 ); else create_rand( &src, 5, 6, 2, 3 );
    zNURBS3DSetSlice( &src, 7, 8 );
    if( zNURBS3DClone( &src, &dest ) != &dest || !nurbs_equal( &src, &dest, 0 ) ) result_clone = false;
    for( i=0; i<100; i++ ){
      u = rand_param( &src, 0 );
      v = rand_param( &src, 1 );
      zNURBS3DVec( &src, u, v, &p );
      if( zNURBS3DXform( &src, &f, &dest ) != &dest ) result_xform = false;
      zNURBS3DVec( &dest, u, v, &q );
      if( zVec3DDist( zXform3D( &f, &p, &r ), &q ) > zTOL ) result_xform = false;
      if( zNURBS3DXformInv( &dest, &f, &dest ) != &dest ) result_xform = false; /* in place */
      zNURBS3DVec( &dest, u, v, &q );
      if( zVec3DDist( &p, &q ) > zTOL ) result_xform = false;
    }
    zNURBS3DDestroy( &src );
    zNURBS3DDestroy( &dest );
  }
  create_rand( &src, 5, 6, 2, 3 );
  create_rand( &other, 5, 7, 2, 3 );
  zEchoOff();
  result_mismatch = !zNURBS3DCopy( &src, &other ) && !zNURBS3DXform( &src, &f, &other );
  zEchoOn();
  zNURBS3DDestroy( &src );
  zNURBS3DDestroy( &other );
  zAssert( zNURBS3DClone, result_clone );
  zAssert( zNURBS3DXform + zNURBS3DXformInv, result_xform );
  zAssert( zNURBS3DCopy + zNURBS3DXform (size mismatch), result_mismatch );
}

void assert_mirror(void)
{
  zNURBS3D src, dest;
  zVec3D p, q, n, m;
  double u, v;
  int axis, i, curve;
  bool result = true;

  for( curve=0; curve<2; curve++ )
    for( axis=zX; axis<=zZ; axis++ ){
      if( curve ) create_rand( &src, 1, 6, 0, 3 ); else create_rand( &src, 5, 6, 2, 3 );
      if( zNURBS3DMirror( &src, &dest, (zAxis)axis ) != &dest ) result = false;
      for( i=0; i<100; i++ ){
        u = rand_param( &src, 0 );
        v = rand_param( &src, 1 );
        zNURBS3DVecNorm( &src, u, v, &p, &n );
        zNURBS3DVecNorm( &dest, zNURBS3DKnotS(&src,0)+zNURBS3DKnotE(&src,0)-u, v, &q, &m );
        p.e[axis] *= -1;
        n.e[axis] *= -1;
        if( zVec3DDist( &p, &q ) > zTOL || zVec3DDist( &n, &m ) > 1.0e-9 ) result = false;
      }
      zNURBS3DDestroy( &src );
      zNURBS3DDestroy( &dest );
    }
  zEchoOff();
  create_rand( &src, 5, 6, 2, 3 );
  if( zNURBS3DMirror( &src, &dest, zXA ) ) result = false;
  zEchoOn();
  zNURBS3DDestroy( &src );
  zAssert( zNURBS3DMirror, result );
}

/* closed surfaces and those mirrored: the inside is kept, and polyhedra have positive volumes */
void assert_closed(void)
{
  zNURBS3D nurbs[2];
  zShape3D shape, mirror;
  zSphere3D sphere;
  zBox3D box;
  zCone3D cone;
  zECyl3D ecyl;
  zPH3D ph;
  zVec3D c1, c2, p, q;
  double vol = 0, volph, d;
  int i, j, k;
  bool result_dist = true, result_ph = true, result_shape = true;

  zVec3DCreate( &c1, 0.1, 0.2, 0.3 );
  zVec3DCreate( &c2, 0.3, 0.1, 2.3 );
  for( k=0; k<5; k++ ){
    switch( k ){
    case 0: zSphere3DCreate( &sphere, &c1, 1, 0 ); zSphere3DToNURBS( &sphere, &nurbs[0] ); vol = zSphere3DVolume( &sphere ); break;
    case 1: zBox3DCreateAlign( &box, &c1, 1, 2, 3 ); zBox3DToNURBS( &box, &nurbs[0] ); vol = zBox3DVolume( &box ); break;
    case 2: zCone3DCreate( &cone, &c1, &c2, 1, 0 ); zCone3DToNURBS( &cone, &nurbs[0] ); vol = zCone3DVolume( &cone ); break;
    case 3: zECyl3DCreate( &ecyl, &c1, &c2, 1, 2, ZVEC3DX, 0 ); zECyl3DToNURBS( &ecyl, &nurbs[0] ); vol = zECyl3DVolume( &ecyl ); break;
    case 4: zNURBS3DCreateTorus( &nurbs[0], &c1, ZVEC3DX, ZVEC3DY, ZVEC3DZ, 2, 0.5 ); vol = 2*zPI*zPI*2*0.25; break;
    }
    zNURBS3DMirror( &nurbs[0], &nurbs[1], zX );
    for( i=0; i<20; i++ ){
      zVec3DCreate( &p, zRandF(-3,3), zRandF(-3,3), zRandF(-3,3) );
      zVec3DCopy( &p, &q );
      q.e[zX] *= -1;
      d = zNURBS3DSignedDistFromPoint( &nurbs[0], &p );
      if( fabs( d - zNURBS3DSignedDistFromPoint( &nurbs[1], &q ) ) > 1.0e-9 ) result_dist = false;
    }
    for( j=0; j<2; j++ ){
      zNURBS3DSetSlice( &nurbs[j], 120, 60 );
      if( zNURBS3DToPH( &nurbs[j], &ph ) != &ph ) result_ph = false;
      volph = zPH3DVolume( &ph );
      if( fabs( volph - vol ) > 0.01 * vol ){
        eprintf( "%d %d: volume %g / %g\n", k, j, volph, vol );
        result_ph = false;
      }
      zPH3DDestroy( &ph );
    }
    zShape3DInit( &shape );
    zShape3DInit( &mirror );
    shape.com = &zeo_shape3d_nurbs_com;
    shape.body = &nurbs[0];
    zNameSet( &shape, "nurbs" );
    if( zShape3DMirror( &shape, &mirror, zX ) != &mirror || !nurbs_equal( zShape3DNURBS(&mirror), &nurbs[1], 0 ) ) result_shape = false;
    zShape3DDestroy( &mirror );
    zNameFree( &shape );
    zShape3DInit( &shape );
    for( j=0; j<2; j++ ) zNURBS3DDestroy( &nurbs[j] );
  }
  zAssert( zNURBS3DSignedDistFromPoint (mirrored surface), result_dist );
  zAssert( zNURBS3DToPH, result_ph );
  zAssert( zShape3DMirror (NURBS), result_shape );
}

/* signed distances from closed surfaces with poles compared with those from the original shapes, where the
 * surfaces are far from the origin, or have a knot close to an end. A half of points are near the axis, on
 * which multiple points on the surface can be at the same distance. */
void assert_signed_dist_pole(void)
{
  zNURBS3D nurbs;
  zSphere3D sphere;
  zCone3D cone;
  zEllips3D ellips;
  zVec3D c1, c2, p;
  double ofs, r, d, ans, tol;
  int i, j, k;
  const double offset[] = { 0, 1.0e3, 1.0e5 };
  const int num = 500;
  bool result = true, result_sign = true;

  for( i=0; i<3; i++ ){
    ofs = offset[i];
    tol = 1.0e-9 + 1.0e-11 * ofs;
    zVec3DCreate( &c1, ofs+0.1, 2*ofs+0.2,-3*ofs-0.3 );
    zVec3DCreate( &c2, ofs+0.1, 2*ofs+0.2,-3*ofs+1.7 );
    for( j=0; j<6; j++ ){
      switch( j % 3 ){
      case 0: zSphere3DCreate( &sphere, &c1, 1, 0 ); zSphere3DToNURBS( &sphere, &nurbs ); break;
      case 1: zCone3DCreate( &cone, &c1, &c2, 1, 0 ); zCone3DToNURBS( &cone, &nurbs ); break;
      case 2: zEllips3DCreate( &ellips, &c1, ZVEC3DX, ZVEC3DY, ZVEC3DZ, 1, 0.7, 0.4, 0 ); zEllips3DToNURBS( &ellips, &nurbs ); break;
      }
      if( j >= 3 ) zNURBS3DInsertKnot( &nurbs, 0, zNURBS3DKnotS(&nurbs,0) + 1.0e-6 );
      for( k=0; k<num; k++ ){
        r = k % 2 == 0 ? 3 : pow( 10, zRandF(-13,-1) );
        zVec3DCreate( &p, c1.c.x+zRandF(-r,r), c1.c.y+zRandF(-r,r), c1.c.z+zRandF(-4,4) );
        ans = j % 3 == 0 ? zSphere3DSignedDistFromPoint( &sphere, &p ) :
              j % 3 == 1 ? zCone3DSignedDistFromPoint( &cone, &p ) : zEllips3DSignedDistFromPoint( &ellips, &p );
        d = zNURBS3DSignedDistFromPoint( &nurbs, &p );
        if( fabs( fabs(d) - fabs(ans) ) > tol ) result = false;
        if( fabs( ans ) > tol && d * ans < 0 ) result_sign = false;
      }
      zNURBS3DDestroy( &nurbs );
    }
  }
  zAssert( zNURBS3DSignedDistFromPoint (poles), result );
  zAssert( zNURBS3DSignedDistFromPoint (sign around poles), result_sign );
}

/* Euler characteristic of a polyhedron, or -1 if there is an edge that is not shared by two faces in
 * the opposite directions */
int euler(const zPH3D *ph)
{
  int i, j, k, l, v1, v2, count;

  for( i=0; i<zPH3DFaceNum(ph); i++ )
    for( j=0; j<3; j++ ){
      v1 = zPH3DFaceVert(ph,i,j) - zPH3DVertBuf(ph);
      v2 = zPH3DFaceVert(ph,i,(j+1)%3) - zPH3DVertBuf(ph);
      for( count=0, k=0; k<zPH3DFaceNum(ph); k++ )
        for( l=0; l<3; l++ )
          if( zPH3DFaceVert(ph,k,l) == zPH3DVert(ph,v2) && zPH3DFaceVert(ph,k,(l+1)%3) == zPH3DVert(ph,v1) ) count++;
      if( count != 1 ) return -1;
    }
  return zPH3DVertNum(ph) - zPH3DFaceNum(ph) / 2;
}

/* poles and seams are merged independently of the scale and the location */
void assert_to_ph_merge(void)
{
  const double scale[] = { 1.0e-6, 1, 1.0e6 };
  zNURBS3D nurbs;
  zSphere3D sphere;
  zPH3D ph;
  zVec3D c;
  int i;
  bool result = true;

  for( i=0; i<3; i++ ){
    zVec3DCreate( &c, 0.1*scale[i], 0.2*scale[i], -0.3*scale[i] );
    zSphere3DCreate( &sphere, &c, scale[i], 0 );
    zSphere3DToNURBS( &sphere, &nurbs );
    zNURBS3DSetSlice( &nurbs, 12, 8 );
    zNURBS3DToPH( &nurbs, &ph );
    if( zPH3DVertNum(&ph) != 12*7+2 || zPH3DFaceNum(&ph) != 12*7*2 || euler( &ph ) != 2 ) result = false;
    zPH3DDestroy( &ph );
    zNURBS3DDestroy( &nurbs );
    zNURBS3DCreateTorus( &nurbs, &c, ZVEC3DX, ZVEC3DY, ZVEC3DZ, 2*scale[i], 0.5*scale[i] );
    zNURBS3DSetSlice( &nurbs, 12, 8 );
    zNURBS3DToPH( &nurbs, &ph );
    if( zPH3DVertNum(&ph) != 12*8 || zPH3DFaceNum(&ph) != 12*8*2 || euler( &ph ) != 0 ) result = false;
    zPH3DDestroy( &ph );
    zNURBS3DDestroy( &nurbs );
  }
  /* a curve */
  create_rand( &nurbs, 1, 6, 0, 3 );
  if( !zNURBS3DToPH( &nurbs, &ph ) || zPH3DVertNum(&ph) != zNURBS3DSlice(&nurbs,1) + 1 || zPH3DFaceNum(&ph) != 0 ) result = false;
  zPH3DDestroy( &ph );
  zNURBS3DDestroy( &nurbs );
  zAssert( zNURBS3DToPH (merge of vertices), result );
}

bool read_nurbs(zNURBS3D *nurbs)
{
  ZTK ztk;
  bool ret;

  ZTKInit( &ztk );
  if( !ZTKParse( &ztk, TEST_FILE ) ) return false;
  ZTKTagRewind( &ztk );
  ret = zNURBS3DFromZTK( nurbs, &ztk ) == nurbs;
  ZTKDestroy( &ztk );
  return ret;
}

bool read_str(zNURBS3D *nurbs, const char *str)
{
  FILE *fp;

  if( !( fp = fopen( TEST_FILE, "w" ) ) ) return false;
  fprintf( fp, "[nurbs]\n%s", str );
  fclose( fp );
  return read_nurbs( nurbs );
}

/* maximum distance between points on two NURBS at the same parameters */
double max_deviation(const zNURBS3D *n1, const zNURBS3D *n2)
{
  const int n = 60;
  zVec3D p1, p2;
  double u, v, d, dmax = 0;
  int i, j, nu;

  nu = zNURBS3DCPNum(n1,0) == 1 ? 0 : n;
  for( i=0; i<=nu; i++ ){
    u = nu == 0 ? 0 : zNURBS3DKnotS(n1,0) + ( zNURBS3DKnotE(n1,0) - zNURBS3DKnotS(n1,0) ) * i / nu;
    for( j=0; j<=n; j++ ){
      v = zNURBS3DKnotS(n1,1) + ( zNURBS3DKnotE(n1,1) - zNURBS3DKnotS(n1,1) ) * j / n;
      zNURBS3DVec( n1, u, v, &p1 );
      zNURBS3DVec( n2, u, v, &p2 );
      if( ( d = zVec3DDist( &p1, &p2 ) ) > dmax ) dmax = d;
    }
  }
  return dmax;
}

/* multiplicity of a knot */
int knot_multiplicity(const zNURBS3D *nurbs, int axis, double t)
{
  int i, count = 0;

  for( i=0; i<zNURBS3DKnotNum(nurbs,axis); i++ )
    if( zNURBS3DKnot(nurbs,axis,i) == t ) count++;
  return count;
}

/* check if sizes of a NURBS are changed only by dn in an axis */
bool check_size(const zNURBS3D *org, const zNURBS3D *nurbs, int axis, int dn)
{
  return zNURBS3DCPNum(nurbs,axis) == zNURBS3DCPNum(org,axis) + dn && zNURBS3DCPNum(nurbs,1-axis) == zNURBS3DCPNum(org,1-axis) &&
    zNURBS3DKnotNum(nurbs,axis) == zNURBS3DKnotNum(org,axis) + dn && zNURBS3DKnotNum(nurbs,1-axis) == zNURBS3DKnotNum(org,1-axis) &&
    zNURBS3DOrder(nurbs,0) == zNURBS3DOrder(org,0) && zNURBS3DOrder(nurbs,1) == zNURBS3DOrder(org,1) &&
    zNURBS3DSlice(nurbs,0) == zNURBS3DSlice(org,0) && zNURBS3DSlice(nurbs,1) == zNURBS3DSlice(org,1);
}

/* a knot inserted to a surface does not change the shape, and the original surface is recovered by deleting it */
void assert_insert_knot(void)
{
  zNURBS3D org, nurbs;
  int i, r, axis, order[2];
  double t;
  const int num = 60;
  const double tol = 1.0e-10;
  bool result_insert = true, result_delete = true;

  for( i=0; i<num; i++ ){
    axis = i % 2;
    order[0] = zRandI(1,4);
    order[1] = zRandI(1,4);
    create_rand( &org, order[0]+zRandI(2,5), order[1]+zRandI(2,5), order[0], order[1] );
    zNURBS3DSetSlice( &org, 7, 9 );
    t = i % 3 == 0 ? zNURBS3DKnot( &org, axis, order[axis]+1 ) : rand_param( &org, axis ); /* on a knot or between knots */
    zNURBS3DClone( &org, &nurbs );
    zEchoOff();
    r = zNURBS3DInsertKnot( &nurbs, axis, t );
    zEchoOn();
    if( knot_multiplicity( &org, axis, t ) >= order[axis] ){ /* not to be inserted */
      if( r != -1 || !nurbs_equal( &org, &nurbs, 0 ) ) result_insert = false;
    } else{
      if( r < 0 || zNURBS3DKnot(&nurbs,axis,r) != t || !check_size( &org, &nurbs, axis, 1 ) ||
          max_deviation( &org, &nurbs ) > tol ) result_insert = false;
      if( !zNURBS3DDeleteKnot( &nurbs, axis, r, tol ) || !nurbs_equal( &org, &nurbs, tol ) ) result_delete = false;
    }
    zNURBS3DDestroy( &org );
    zNURBS3DDestroy( &nurbs );
  }
  zAssert( zNURBS3DInsertKnot, result_insert );
  zAssert( zNURBS3DInsertKnot + zNURBS3DDeleteKnot (recovery), result_delete );
}

/* a knot has to be deleted if any deviation is accepted, and the deviation must not exceed the tolerance */
void assert_delete_knot(void)
{
  zNURBS3D org, nurbs;
  int i, j, k, axis, order[2], count = 0;
  double d, tol;
  const int num = 60;
  bool result = true, result_tol = true;

  for( i=0; i<num; i++ ){
    axis = i % 2;
    order[0] = zRandI(1,4);
    order[1] = zRandI(1,4);
    create_rand( &org, order[0]+zRandI(2,5), order[1]+zRandI(2,5), order[0], order[1] );
    for( j=0; j<zNURBS3DCPNum(&org,0); j++ ) /* weights are kept positive after deletion */
      for( k=0; k<zNURBS3DCPNum(&org,1); k++ )
        zNURBS3DSetWeight( &org, j, k, i % 3 == 0 ? 1 : zRandF(1,1.01) );
    j = zRandI( order[axis]+1, zNURBS3DCPNum(&org,axis)-1 );
    zNURBS3DClone( &org, &nurbs );
    if( !zNURBS3DDeleteKnot( &nurbs, axis, j, HUGE_VAL ) ){
      if( i % 3 == 0 ) result = false; /* only failed due to weights */
    } else{
      if( !check_size( &org, &nurbs, axis, -1 ) ) result = false;
      d = max_deviation( &org, &nurbs );
      zNURBS3DDestroy( &nurbs );
      zNURBS3DClone( &org, &nurbs );
      if( zNURBS3DDeleteKnot( &nurbs, axis, j, 0.999*d ) || !nurbs_equal( &org, &nurbs, 0 ) ) result_tol = false;
      for( tol=d; tol<1000*d; tol*=1.5 )
        if( zNURBS3DDeleteKnot( &nurbs, axis, j, tol ) ){
          if( max_deviation( &org, &nurbs ) > tol + zTOL ) result_tol = false;
          count++;
          break;
        }
    }
    zNURBS3DDestroy( &org );
    zNURBS3DDestroy( &nurbs );
  }
  zAssert( zNURBS3DDeleteKnot, result );
  zAssert( zNURBS3DDeleteKnot (tolerance), result_tol && count > 0 );
}

/* curves compared with those of ZM */
void assert_insert_delete_knot_curve(void)
{
  zNURBS3D nurbs;
  zNURBS ans;
  double t;
  int i, j, k, order, size, r;
  const int num = 40;
  bool result = true;

  for( i=0; i<num; i++ ){
    order = i % 5 + 1;
    size = order + zRandI(2,6);
    zNURBS3D1Alloc( &nurbs, size, order );
    zNURBSAlloc( &ans, 3, size, order );
    for( j=0; j<size; j++ ){
      zVec3DCreate( zNURBS3D1CP(&nurbs,j), zRandF(-1,1), zRandF(-1,1), zRandF(-1,1) );
      zNURBS3D1SetWeight( &nurbs, j, zRandF(1,1.2) );
      for( k=0; k<3; k++ ) zVecSetElemNC( zNURBSCP(&ans,j), k, zNURBS3D1CP(&nurbs,j)->e[k] );
      zNURBSSetWeight( &ans, j, zNURBS3D1Weight(&nurbs,j) );
    }
    t = rand_param( &nurbs, 1 );
    if( ( r = zNURBS3D1InsertKnot( &nurbs, t ) ) < 0 || r != zNURBSInsertKnot( &ans, t ) ) result = false;
    for( k=0; k<2; k++ ){
      if( zNURBS3D1CPNum(&nurbs) != zNURBSCPNum(&ans) || zNURBS3DCPNum(&nurbs,0) != 1 ||
          !zVecMatch( nurbs.param[1].knot, ans.param.knot ) ) result = false;
      for( j=0; result && j<zNURBSCPNum(&ans); j++ )
        if( !zEqual( zNURBS3D1Weight(&nurbs,j), zNURBSWeight(&ans,j), zTOL ) ||
            !zEqual( zNURBS3D1CP(&nurbs,j)->c.x, zVecElem(zNURBSCP(&ans,j),0), zTOL ) ||
            !zEqual( zNURBS3D1CP(&nurbs,j)->c.y, zVecElem(zNURBSCP(&ans,j),1), zTOL ) ||
            !zEqual( zNURBS3D1CP(&nurbs,j)->c.z, zVecElem(zNURBSCP(&ans,j),2), zTOL ) ) result = false;
      if( k == 1 ) break;
      r = zRandI( order+1, zNURBSCPNum(&ans)-1 );
      if( zNURBS3D1DeleteKnot( &nurbs, r, HUGE_VAL ) != zNURBSDeleteKnot( &ans, r, HUGE_VAL ) ) result = false;
    }
    zNURBS3DDestroy( &nurbs );
    zNURBSDestroy( &ans );
  }
  zAssert( zNURBS3D1InsertKnot + zNURBS3D1DeleteKnot, result );
}

/* poles and seams of closed surfaces are exactly kept even if they are far from the origin, so that the
 * surfaces are still converted to closed polyhedra, and distances from points do not change */
void assert_insert_delete_knot_closed(void)
{
  zNURBS3D org, nurbs;
  zSphere3D sphere;
  zCone3D cone;
  zPH3D ph, ph_org;
  zVec3D c1, c2, p;
  double t;
  int i, j, k, l, r[8], n, axis;
  bool result = true, result_ph = true, result_dist = true;

  for( k=0; k<6; k++ ){
    if( k < 3 ){
      zVec3DCreate( &c1, 0.1, 0.2, -0.3 );
      zVec3DCreate( &c2, 0.3, 0.1, 1.7 );
    } else{
      zVec3DCreate( &c1, 1000.1, 2000.2, -3000.3 );
      zVec3DCreate( &c2, 1000.3, 2000.1, -2998.3 );
    }
    switch( k % 3 ){
    case 0: zSphere3DCreate( &sphere, &c1, 1, 0 ); zSphere3DToNURBS( &sphere, &org ); break;
    case 1: zCone3DCreate( &cone, &c1, &c2, 1, 0 ); zCone3DToNURBS( &cone, &org ); break;
    case 2: zNURBS3DCreateTorus( &org, &c1, ZVEC3DX, ZVEC3DY, ZVEC3DZ, 2, 0.5 ); break;
    }
    zNURBS3DSetSlice( &org, 12, 8 );
    zNURBS3DClone( &org, &nurbs );
    for( i=0; i<8; i++ ){ /* a short interval is included */
      axis = i % 2;
      t = i < 6 ? rand_param( &org, axis ) : zNURBS3DKnotS(&org,axis) + 1.0e-6;
      if( ( r[i] = zNURBS3DInsertKnot( &nurbs, axis, t ) ) < 0 ) result = false;
    }
    if( max_deviation( &org, &nurbs ) > 3.0e-8 ) result = false;
    n = zNURBS3DCPNum( &nurbs, 0 ) - 1;
    for( j=0; j<zNURBS3DCPNum(&nurbs,1); j++ ) /* seam */
      if( !zVec3DMatch( zNURBS3DCP(&nurbs,0,j), zNURBS3DCP(&nurbs,n,j) ) ) result = false;
    l = zNURBS3DCPNum( &nurbs, 1 ) - 1;
    for( i=0; i<=n; i++ )
      if( k % 3 == 2 ){ /* seam of torus in the other direction */
        if( !zVec3DMatch( zNURBS3DCP(&nurbs,i,0), zNURBS3DCP(&nurbs,i,l) ) ) result = false;
      } else{ /* poles */
        if( !zVec3DMatch( zNURBS3DCP(&nurbs,i,0), zNURBS3DCP(&nurbs,0,0) ) ||
            !zVec3DMatch( zNURBS3DCP(&nurbs,i,l), zNURBS3DCP(&nurbs,0,l) ) ) result = false;
      }
    zNURBS3DToPH( &org, &ph_org );
    zNURBS3DToPH( &nurbs, &ph );
    if( zPH3DVertNum(&ph) != zPH3DVertNum(&ph_org) || zPH3DFaceNum(&ph) != zPH3DFaceNum(&ph_org) ||
        euler( &ph ) != ( k % 3 == 2 ? 0 : 2 ) ) result_ph = false;
    zPH3DDestroy( &ph_org );
    zPH3DDestroy( &ph );
    for( i=0; i<50; i++ ){
      zVec3DCreate( &p, c1.c.x + zRandF(-3,3), c1.c.y + zRandF(-3,3), c1.c.z + zRandF(-3,3) );
      if( fabs( zNURBS3DSignedDistFromPoint( &org, &p ) - zNURBS3DSignedDistFromPoint( &nurbs, &p ) ) > 1.0e-8 ) result_dist = false;
    }
    for( i=7; i>=0; i-- )
      if( !zNURBS3DDeleteKnot( &nurbs, i%2, r[i], 1.0e-7 ) ) result = false;
    if( !check_size( &org, &nurbs, 0, 0 ) || max_deviation( &org, &nurbs ) > 1.0e-6 ) result = false;
    zNURBS3DDestroy( &org );
    zNURBS3DDestroy( &nurbs );
  }
  zAssert( zNURBS3DInsertKnot + zNURBS3DDeleteKnot (closed surface), result );
  zAssert( zNURBS3DInsertKnot + zNURBS3DToPH, result_ph );
  zAssert( zNURBS3DInsertKnot + zNURBS3DSignedDistFromPoint, result_dist );
}

void assert_insert_delete_knot_invalid(void)
{
  zNURBS3D org, nurbs;
  int i;
  bool result = true;

  create_rand( &org, 7, 8, 2, 3 );
  zNURBS3DClone( &org, &nurbs );
  zEchoOff();
  for( i=0; i<2; i++ ){
    if( zNURBS3DInsertKnot( &nurbs, i, zNURBS3DKnotS(&nurbs,i) - 0.1 ) != -1 ||
        zNURBS3DInsertKnot( &nurbs, i, zNURBS3DKnotE(&nurbs,i) + 0.1 ) != -1 ||
        zNURBS3DInsertKnot( &nurbs, i, zNURBS3DKnotS(&nurbs,i) ) != -1 ||
        zNURBS3DDeleteKnot( &nurbs, i, -1, HUGE_VAL ) ||
        zNURBS3DDeleteKnot( &nurbs, i, zNURBS3DOrder(&nurbs,i), HUGE_VAL ) ||
        zNURBS3DDeleteKnot( &nurbs, i, zNURBS3DCPNum(&nurbs,i), HUGE_VAL ) ||
        zNURBS3DDeleteKnot( &nurbs, i, zNURBS3DOrder(&nurbs,i)+1, -1 ) ) result = false;
  }
  if( zNURBS3DInsertKnot( &nurbs, -1, 1 ) != -1 || zNURBS3DInsertKnot( &nurbs, 2, 1 ) != -1 ||
      zNURBS3DDeleteKnot( &nurbs, -1, 4, HUGE_VAL ) || zNURBS3DDeleteKnot( &nurbs, 2, 4, HUGE_VAL ) ) result = false;
  if( !nurbs_equal( &org, &nurbs, 0 ) ) result = false;
  zNURBS3DDestroy( &org );
  zNURBS3DDestroy( &nurbs );
  if( zNURBS3DInsertKnot( &nurbs, 0, 0 ) != -1 || zNURBS3DDeleteKnot( &nurbs, 0, 0, HUGE_VAL ) ) result = false; /* empty */
  zNURBS3D1Alloc( &nurbs, 4, 3 ); /* a curve, which has only one control point in the first axis */
  if( zNURBS3DDeleteKnot( &nurbs, 0, 0, HUGE_VAL ) || zNURBS3DDeleteKnot( &nurbs, 0, 1, HUGE_VAL ) ||
      zNURBS3D1DeleteKnot( &nurbs, 4, HUGE_VAL ) || zNURBS3D1CPNum(&nurbs) != 4 ) result = false;
  for( i=0; i<4; i++ ){ /* zero weights */
    zVec3DCreate( zNURBS3D1CP(&nurbs,i), i, i*i, 0 );
    zNURBS3D1SetWeight( &nurbs, i, i < 2 ? 0 : 1 );
  }
  if( zNURBS3D1InsertKnot( &nurbs, 0.5 * ( zNURBS3D1KnotS(&nurbs) + zNURBS3D1KnotE(&nurbs) ) ) < 0 ) result = false;
  for( i=0; i<5; i++ )
    if( zVec3DIsNan( zNURBS3D1CP(&nurbs,i) ) ) result = false;
  zEchoOn();
  zNURBS3DDestroy( &nurbs );
  zAssert( zNURBS3DInsertKnot + zNURBS3DDeleteKnot (invalid cases), result );
}

void assert_ztk(void)
{
  const char *invalid[] = {
    "slice: 3 3\n", /* neither knots nor control points */
    "uknot: 4 ( 0 0 1 1 )\nsize: 2 2\ncp: 0 0 1 ( 0 0 0 )\n", /* no knots in an axis */
    "uknot: 4 ( 0 0 1 1 )\nvknot: 4 ( 0 0 1 1 )\n", /* no control points */
    "uknot: 4 ( 0 0 1 1 )\nvknot: 3 ( 0 1 2 )\nsize: 2 2\n", /* few knots */
    "uknot: 4 ( 0 0 1 1 )\nvknot: 5 ( 0 0 1 1 1 )\nsize: 2 2\n", /* too many knots */
    "uknot: 4 ( 0 0 1 1 )\nvknot: 4 ( 0 0 1 1 )\nsize: 2 2\ncp: 2 0 1 ( 0 0 0 )\n", /* invalid index */
  };
  zNURBS3D src, dest;
  zPH3D ph;
  FILE *fp;
  int i;
  bool result = true, result_invalid = true, result_slice;

  for( i=0; i<2; i++ ){
    if( i == 0 ) create_rand( &src, 5, 6, 2, 3 ); else create_rand( &src, 1, 6, 0, 3 );
    zNURBS3DSetSlice( &src, 7, 8 );
    fp = fopen( TEST_FILE, "w" );
    fprintf( fp, "[nurbs]\n" );
    zNURBS3DFPrintZTK( fp, &src );
    fclose( fp );
    if( !read_nurbs( &dest ) || !nurbs_equal( &src, &dest, 1.0e-9 ) ) result = false;
    zNURBS3DDestroy( &src );
    zNURBS3DDestroy( &dest );
  }
  zEchoOff();
  for( i=0; i<(int)(sizeof(invalid)/sizeof(invalid[0])); i++ ){
    if( read_str( &dest, invalid[i] ) || zNURBS3DCPNum(&dest,0) != 0 || dest.param[0].knot || dest.param[1].knot ){
      eprintf( "case %d\n", i );
      result_invalid = false;
    }
    zNURBS3DDestroy( &dest );
  }
  zEchoOn();
  result_slice = read_str( &dest, "uknot: 4 ( 0 0 1 1 )\nvknot: 4 ( 0 0 1 1 )\nsize: 2 2\n"
    "cp: 0 0 1 ( 0 0 0 )\ncp: 0 1 1 ( 0 1 0 )\ncp: 1 0 1 ( 1 0 0 )\ncp: 1 1 1 ( 1 1 0 )\n" ) &&
    zNURBS3DSlice(&dest,0) == ZM_BSPLINE_DEFAULT_SLICE && zNURBS3DSlice(&dest,1) == ZM_BSPLINE_DEFAULT_SLICE &&
    zNURBS3DToPH( &dest, &ph ) && zPH3DFaceNum(&ph) == 2*ZM_BSPLINE_DEFAULT_SLICE*ZM_BSPLINE_DEFAULT_SLICE;
  zPH3DDestroy( &ph );
  zNURBS3DDestroy( &dest );
  remove( TEST_FILE );
  zAssert( zNURBS3DFPrintZTK + zNURBS3DFromZTK, result );
  zAssert( zNURBS3DFromZTK (invalid data), result_invalid );
  zAssert( zNURBS3DFromZTK (default slices), result_slice );
}

void assert_empty(void)
{
  zNURBS3D nurbs, dest;
  zPH3D ph;
  zVec3D p, cp;
  FILE *fp;
  bool result;

  zNURBS3DInit( &nurbs );
  zVec3DZero( &p );
  zEchoOff();
  result = !zNURBS3DVec( &nurbs, 0, 0, &cp ) && !zNURBS3DVecNorm( &nurbs, 0, 0, &cp, &p ) &&
    zNURBS3DClosest( &nurbs, &p, &cp, NULL, NULL ) == HUGE_VAL && zNURBS3DDistFromPoint( &nurbs, &p ) == HUGE_VAL &&
    zNURBS3DSignedDistFromPoint( &nurbs, &p ) == HUGE_VAL && !zNURBS3DPointIsInside( &nurbs, &p, 0 ) &&
    !zNURBS3DToPH( &nurbs, &ph ) && !zNURBS3DClone( &nurbs, &dest ) && !zNURBS3DMirror( &nurbs, &dest, zX );
  zNURBS3DAlloc( &nurbs, 3, 3, 2, 2 );
  zNURBS3DSetWeight( &nurbs, 0, 0, 0 );
  if( zNURBS3DToPH( &nurbs, &ph ) ) result = false; /* a point is not defined due to a zero weight */
  zEchoOn();
  zPH3DDestroy( &ph );
  zNURBS3DDestroy( &nurbs );
  if( ( fp = fopen( TEST_FILE, "w" ) ) ){
    zNURBS3DFPrintZTK( fp, &nurbs );
    fclose( fp );
    remove( TEST_FILE );
  }
  zAssert( zNURBS3D (empty), result );
}

void assert_chord_length_param(void)
{
  zNURBS3D nurbs;
  zVec3DArray point;
  zVec2DArray param;
  int i, j, k;
  double r, us, ue, vs, ve;
  const double x[] = { 0, 1, 3, 4 }, y[] = { 0, 3, 4, 9, 10 };
  bool result = true, result_pole = true, result_invalid = true;

  zVec3DArrayAlloc( &point, 20 );
  zVec2DArrayAlloc( &param, 20 );
  create_rand( &nurbs, 5, 6, 2, 3 );
  zNURBS3DKnotScale( &nurbs, 0, -1, 2 );
  us = zNURBS3DKnotS(&nurbs,0); ue = zNURBS3DKnotE(&nurbs,0);
  vs = zNURBS3DKnotS(&nurbs,1); ve = zNURBS3DKnotE(&nurbs,1);
  for( i=0; i<4; i++ )
    for( j=0; j<5; j++ )
      zVec3DCreate( zArrayElemNC(&point,i*5+j), x[i], y[j], 1 );
  if( zNURBS3DChordLengthParam( &nurbs, &point, 4, 5, &param ) != &param ) result = false;
  for( i=0; i<4; i++ )
    for( j=0; j<5; j++ )
      if( !zEqual( zArrayElemNC(&param,i*5+j)->c.x, us + (ue-us)*x[i]/4, zTOL ) ||
          !zEqual( zArrayElemNC(&param,i*5+j)->c.y, vs + (ve-vs)*y[j]/10, zTOL ) ) result = false;
  /* the ends are exact */
  if( zArrayElemNC(&param,0)->c.x != us || zArrayElemNC(&param,19)->c.x != ue ||
      zArrayElemNC(&param,0)->c.y != vs || zArrayElemNC(&param,19)->c.y != ve ) result = false;
  /* rows that almost shrink to points */
  for( k=0, i=0; i<4; i++ )
    for( j=0; j<5; j++, k++ ){
      r = sin( zPI * i / 3 ); /* not exactly zero for i=3 */
      zVec3DCreate( zArrayElemNC(&point,k), r*cos(zPI_2*j/4), r*sin(zPI_2*j/4), cos(zPI*i/3) );
    }
  zNURBS3DChordLengthParam( &nurbs, &point, 4, 5, &param );
  for( i=0; i<4; i++ )
    for( j=0; j<5; j++ )
      if( !zEqual( zArrayElemNC(&param,i*5+j)->c.x, us + (ue-us)*i/3, zTOL ) ||
          !zEqual( zArrayElemNC(&param,i*5+j)->c.y, vs + (ve-vs)*j/4, zTOL ) ) result_pole = false;
  /* coincident points */
  for( k=0; k<20; k++ ) zVec3DZero( zArrayElemNC(&point,k) );
  zNURBS3DChordLengthParam( &nurbs, &point, 4, 5, &param );
  for( i=0; i<4; i++ )
    for( j=0; j<5; j++ )
      if( !zEqual( zArrayElemNC(&param,i*5+j)->c.x, us + (ue-us)*i/3, zTOL ) ||
          !zEqual( zArrayElemNC(&param,i*5+j)->c.y, vs + (ve-vs)*j/4, zTOL ) ) result_pole = false;
  zEchoOff();
  if( zNURBS3DChordLengthParam( &nurbs, &point, 4, 4, &param ) || zNURBS3DChordLengthParam( &nurbs, &point, 0, 5, &param ) ||
      zNURBS3DChordLengthParam( &nurbs, &point, -4, -5, &param ) ) result_invalid = false;
  zVec2DArrayFree( &param );
  zVec2DArrayAlloc( &param, 19 );
  if( zNURBS3DChordLengthParam( &nurbs, &point, 4, 5, &param ) ) result_invalid = false;
  zNURBS3DDestroy( &nurbs );
  if( zNURBS3DChordLengthParam( &nurbs, &point, 4, 5, &param ) ) result_invalid = false;
  zEchoOn();
  zVec3DArrayFree( &point );
  zVec2DArrayFree( &param );
  zAssert( zNURBS3DChordLengthParam, result );
  zAssert( zNURBS3DChordLengthParam (poles and coincident points), result_pole );
  zAssert( zNURBS3DChordLengthParam (invalid sizes), result_invalid );
}

/* sample points on a NURBS at random parameters, among which the first ones are at the corners. */
void sample_points(const zNURBS3D *nurbs, int n, zVec3DArray *point, zVec2DArray *param)
{
  int i;
  zVec2D *t;

  zVec3DArrayAlloc( point, n );
  zVec2DArrayAlloc( param, n );
  for( i=0; i<n; i++ ){
    t = zArrayElemNC(param,i);
    t->c.x = i < 4 ? ( i / 2 ? zNURBS3DKnotE(nurbs,0) : zNURBS3DKnotS(nurbs,0) ) : rand_param( nurbs, 0 );
    t->c.y = i < 4 ? ( i % 2 ? zNURBS3DKnotE(nurbs,1) : zNURBS3DKnotS(nurbs,1) ) : rand_param( nurbs, 1 );
    zNURBS3DVec( nurbs, t->c.x, t->c.y, zArrayElemNC(point,i) );
  }
}

/* root mean square of the errors */
double fit_error(const zNURBS3D *nurbs, const zVec3DArray *point, const zVec2DArray *param)
{
  zVec3D p;
  double e = 0;
  int i;

  for( i=0; i<zArraySize(point); i++ ){
    if( !zNURBS3DVec( nurbs, zArrayElemNC(param,i)->c.x, zArrayElemNC(param,i)->c.y, &p ) ) return HUGE_VAL;
    e += zVec3DSqrDist( &p, zArrayElemNC(point,i) );
  }
  return sqrt( e / zArraySize(point) );
}

void perturb_points(zVec3DArray *point, double d)
{
  zVec3D *p;
  int i;

  for( i=0; i<zArraySize(point); i++ ){
    p = zArrayElemNC(point,i);
    zVec3DCreate( p, p->c.x+zRandF(-d,d), p->c.y+zRandF(-d,d), p->c.z+zRandF(-d,d) );
  }
}

void clear_cp(zNURBS3D *nurbs)
{
  int i, j;

  for( i=0; i<zNURBS3DCPNum(nurbs,0); i++ )
    for( j=0; j<zNURBS3DCPNum(nurbs,1); j++ ) zVec3DZero( zNURBS3DCP(nurbs,i,j) );
}

/* the original control points are found from scattered points on a surface, a curve and a curve along the
 * first axis */
void assert_fit_exact(void)
{
  const int size[][4] = { { 5, 6, 2, 3 }, { 1, 6, 0, 3 }, { 6, 1, 3, 0 } };
  zNURBS3D org, nurbs;
  zVec3DArray point;
  zVec2DArray param;
  int i, k;
  bool result = true;

  for( k=0; k<3; k++ )
    for( i=0; i<20; i++ ){
      create_rand( &org, size[k][0], size[k][1], size[k][2], size[k][3] );
      sample_points( &org, 500, &point, &param );
      zNURBS3DClone( &org, &nurbs );
      clear_cp( &nurbs );
      if( zNURBS3DFit( &nurbs, &point, &param, 0, 0, 0 ) != 0 || !nurbs_equal( &org, &nurbs, 1.0e-6 ) ){
        eprintf( "case %d: error = %g\n", k, fit_error( &nurbs, &point, &param ) );
        result = false;
      }
      zNURBS3DDestroy( &org );
      zNURBS3DDestroy( &nurbs );
      zVec3DArrayFree( &point );
      zVec2DArrayFree( &param );
    }
  zAssert( zNURBS3DFit (control points), result );
}

/* the error decreases by any variables, and only the variables specified are modified */
void assert_fit_flag(void)
{
  zNURBS3D org, nurbs, linear;
  zVec3DArray point;
  zVec2DArray param, param_org;
  int flag, i, j, k, ret, size1, order1;
  double e0, e;
  bool result = true, moved, same;

  for( k=0; k<2; k++ ){
    size1 = k == 0 ? 6 : 1;
    order1 = k == 0 ? 2 : 0;
    create_rand( &org, size1, 7, order1, 3 );
    sample_points( &org, 600, &point, &param_org );
    zVec2DArrayAlloc( &param, zArraySize(&point) );
    for( flag=1; flag<=ZM_NURBS_FIT_ALL; flag++ ){
      zNURBS3DAlloc( &nurbs, size1, 7, order1, 3 ); /* different knots and weights */
      zNURBS3DClone( &nurbs, &linear );
      memcpy( zArrayBuf(&param), zArrayBuf(&param_org), sizeof(zVec2D)*zArraySize(&param) );
      zNURBS3DFit( &linear, &point, &param, 0, 0, 0 );
      e0 = fit_error( &linear, &point, &param );
      ret = zNURBS3DFit( &nurbs, &point, &param, flag, 1.0e-4, 30 );
      e = fit_error( &nurbs, &point, &param ); /* evaluated with the returned values */
      if( ret < 1 || ret > 30 || !( e < e0 ) ){
        eprintf( "flag = %d: count = %d, error = %g -> %g\n", flag, ret, e0, e );
        result = false;
      }
      same = memcmp( zArrayBuf(&param), zArrayBuf(&param_org), sizeof(zVec2D)*zArraySize(&param) ) == 0;
      if( same == !!( flag & ZM_NURBS_FIT_PARAM ) ) result = false;
      for( moved=false, i=0; i<size1; i++ )
        for( j=0; j<7; j++ ) if( zNURBS3DWeight(&nurbs,i,j) != 1 ) moved = true;
      if( moved != !!( flag & ZM_NURBS_FIT_WEIGHT ) ) result = false;
      for( i=0; i<2; i++ ){
        moved = !zVecEqual( nurbs.param[i].knot, linear.param[i].knot, 0 );
        if( moved != ( ( flag & ZM_NURBS_FIT_KNOT ) && zNURBS3DCPNum(&nurbs,i) > 1 ) ) result = false;
      }
      zNURBS3DDestroy( &nurbs );
      zNURBS3DDestroy( &linear );
    }
    zNURBS3DDestroy( &org );
    zVec3DArrayFree( &point );
    zVec2DArrayFree( &param );
    zVec2DArrayFree( &param_org );
  }
  zAssert( zNURBS3DFit (weights + parameters + knots), result );
}

void assert_fit_fix(void)
{
  const int edge[] = { ZEO_NURBS3D_FIT_FIX_EDGE_US, ZEO_NURBS3D_FIT_FIX_EDGE_UE, ZEO_NURBS3D_FIT_FIX_EDGE_VS, ZEO_NURBS3D_FIT_FIX_EDGE_VE };
  zNURBS3D org, nurbs;
  zVec3DArray point;
  zVec2DArray param;
  zVec3D *cp;
  int bit, flag, opt, i, j, k, size1;
  bool fixed, corner, result_corner = true, result_edge = true;

  for( k=0; k<2; k++ ){
    size1 = k == 0 ? 5 : 1;
    create_rand( &org, size1, 6, k == 0 ? 2 : 0, 3 );
    sample_points( &org, 400, &point, &param );
    if( k == 1 ) /* a curve is independent of the first parameter */
      for( i=0; i<zArraySize(&param); i++ ) zArrayElemNC(&param,i)->c.x = 100;
    perturb_points( &point, 0.1 );
    for( opt=0; opt<2; opt++ )
      for( bit=0; bit<32; bit++ ){
        flag = opt ? ZM_NURBS_FIT_ALL : 0;
        for( i=0; i<4; i++ ) if( bit & ( 1 << i ) ) flag |= edge[i];
        if( bit & 16 ) flag |= ZM_NURBS_FIT_FIX_END;
        zNURBS3DClone( &org, &nurbs );
        if( zNURBS3DFit( &nurbs, &point, &param, flag, 0, 5 ) < 0 ){
          result_edge = false;
          zNURBS3DDestroy( &nurbs );
          continue;
        }
        for( i=0; i<size1; i++ )
          for( j=0; j<6; j++ ){
            cp = zNURBS3DCP(&nurbs,i,j);
            fixed = ( size1 > 1 && ( ( i == 0 && ( bit & 1 ) ) || ( i == size1-1 && ( bit & 2 ) ) ) ) ||
              ( j == 0 && ( bit & 4 ) ) || ( j == 5 && ( bit & 8 ) );
            corner = ( bit & 16 ) && ( i == 0 || i == size1-1 ) && ( j == 0 || j == 5 );
            if( fixed != zVec3DMatch( cp, zNURBS3DCP(&org,i,j) ) ) result_edge = false;
            if( ( fixed || !opt ) != ( zNURBS3DWeight(&nurbs,i,j) == zNURBS3DWeight(&org,i,j) ) ) result_edge = false;
            if( !fixed && ( i == 0 || i == size1-1 ) && ( j == 0 || j == 5 ) &&
                corner != zVec3DMatch( cp, zArrayElemNC(&point,(i>0?2:0)+(j>0?1:0)) ) ) result_corner = false;
          }
        zNURBS3DDestroy( &nurbs );
      }
    zNURBS3DDestroy( &org );
    zVec3DArrayFree( &point );
    zVec2DArrayFree( &param );
  }
  zAssert( zNURBS3DFit (fix corners), result_corner );
  zAssert( zNURBS3DFit (fix edges), result_edge );
}

/* a sphere sampled on a grid with poles and a seam */
void assert_fit_grid(void)
{
  const int n1 = 41, n2 = 21;
  zNURBS3D nurbs;
  zVec3DArray point;
  zVec2DArray param;
  zVec3D p;
  double th, ph, dmax = 0;
  int i, j;

  zNURBS3DAlloc( &nurbs, 12, 8, 3, 3 );
  zVec3DArrayAlloc( &point, n1*n2 );
  zVec2DArrayAlloc( &param, n1*n2 );
  for( i=0; i<n1; i++ )
    for( j=0; j<n2; j++ ){
      th = zPIx2 * i / ( n1 - 1 );
      ph = zPI * j / ( n2 - 1 );
      zVec3DCreate( zArrayElemNC(&point,i*n2+j), sin(ph)*cos(th), sin(ph)*sin(th), -cos(ph) );
    }
  zNURBS3DChordLengthParam( &nurbs, &point, n1, n2, &param );
  zNURBS3DFit( &nurbs, &point, &param, ZM_NURBS_FIT_FIX_END, 0, 0 );
  for( i=0; i<=100; i++ )
    for( j=0; j<=100; j++ ){
      zNURBS3DVec( &nurbs, zNURBS3DKnotE(&nurbs,0)*i/100, zNURBS3DKnotE(&nurbs,1)*j/100, &p );
      dmax = zMax( dmax, fabs( zVec3DNorm(&p) - 1 ) );
    }
  if( dmax > 0.01 ) eprintf( "maximum error = %g\n", dmax );
  zNURBS3DDestroy( &nurbs );
  zVec3DArrayFree( &point );
  zVec2DArrayFree( &param );
  zAssert( zNURBS3DChordLengthParam + zNURBS3DFit (sphere), dmax <= 0.01 );
}

/* a curve is equivalent to zNURBS */
void assert_fit_curve(void)
{
  const int flag[] = { 0, ZM_NURBS_FIT_FIX_END, ZM_NURBS_FIT_PARAM, ZM_NURBS_FIT_KNOT | ZM_NURBS_FIT_FIX_END, ZM_NURBS_FIT_ALL };
  const int n = 50;
  zNURBS3D nurbs;
  zNURBS ans;
  zVec3DArray point;
  zVecArray vec;
  int i, k;
  bool result = true;

  zVec3DArrayAlloc( &point, n );
  zArrayAlloc( &vec, zVec, n );
  for( i=0; i<n; i++ ){
    zVec3DCreate( zArrayElemNC(&point,i), cos(0.1*i)+zRandF(-0.01,0.01), sin(0.1*i), 0.02*i );
    *zArrayElemNC(&vec,i) = zVecCloneArray( zArrayElemNC(&point,i)->e, 3 );
  }
  for( k=0; k<(int)(sizeof(flag)/sizeof(flag[0])); k++ ){
    zNURBS3D1Alloc( &nurbs, 8, 3 );
    zNURBSAlloc( &ans, 3, 8, 3 );
    if( zNURBS3DFit( &nurbs, &point, NULL, flag[k], 0, 0 ) != zNURBSFit( &ans, &vec, NULL, flag[k], 0, 0 ) ) result = false;
    for( i=0; i<8; i++ )
      if( !zEqual( zNURBS3D1Weight(&nurbs,i), zNURBSWeight(&ans,i), 1.0e-9 ) ||
          !zEqual( zNURBS3D1CP(&nurbs,i)->c.x, zVecElem(zNURBSCP(&ans,i),0), 1.0e-9 ) ||
          !zEqual( zNURBS3D1CP(&nurbs,i)->c.y, zVecElem(zNURBSCP(&ans,i),1), 1.0e-9 ) ||
          !zEqual( zNURBS3D1CP(&nurbs,i)->c.z, zVecElem(zNURBSCP(&ans,i),2), 1.0e-9 ) ) result = false;
    if( !zVecEqual( nurbs.param[1].knot, ans.param.knot, 1.0e-9 ) ) result = false;
    zNURBS3DDestroy( &nurbs );
    zNURBSDestroy( &ans );
  }
  for( i=0; i<n; i++ ) zVecFree( *zArrayElemNC(&vec,i) );
  zArrayFree( &vec );
  zVec3DArrayFree( &point );
  zAssert( zNURBS3DFit (curve), result );
}

/* maximum gap and angle between the both ends of an axis */
void seam_gap(const zNURBS3D *nurbs, int axis, double *gap, double *angle)
{
  zVec3D p[2], n[2];
  double t[2];
  int i, k;

  *gap = *angle = 0;
  for( i=1; i<50; i++ ){
    t[1-axis] = zNURBS3DKnotS(nurbs,1-axis) + ( zNURBS3DKnotE(nurbs,1-axis) - zNURBS3DKnotS(nurbs,1-axis) ) * i / 50;
    for( k=0; k<2; k++ ){
      t[axis] = k == 0 ? zNURBS3DKnotS(nurbs,axis) : zNURBS3DKnotE(nurbs,axis);
      if( zNURBS3DCPNum(nurbs,0) == 1 )
        zNURBS3D1VecTan( nurbs, 0, t[1], &p[k], &n[k] );
      else
        zNURBS3DVecNorm( nurbs, t[0], t[1], &p[k], &n[k] );
    }
    *gap = zMax( *gap, zVec3DDist( &p[0], &p[1] ) );
    *angle = zMax( *angle, zVec3DDist( &n[0], &n[1] ) );
  }
}

/* noisy points on a torus-like surface, a curve is that along the second axis */
void create_closed_points(int n1, int n2, double noise, zVec3DArray *point)
{
  int i, j;
  double th, ph;

  zVec3DArrayAlloc( point, n1*n2 );
  for( i=0; i<n1; i++ )
    for( j=0; j<n2; j++ ){
      th = n1 == 1 ? 0 : zPIx2 * i / ( n1 - 1 );
      ph = zPIx2 * j / ( n2 - 1 );
      zVec3DCreate( zArrayElemNC(point,i*n2+j), (2+cos(ph))*cos(th), (2+cos(ph))*sin(th), sin(ph) );
    }
  perturb_points( point, noise );
  for( i=0; i<n1; i++ ) zVec3DCopy( zArrayElemNC(point,i*n2), zArrayElemNC(point,i*n2+n2-1) );
  for( j=0; j<n2; j++ ) zVec3DCopy( zArrayElemNC(point,j), zArrayElemNC(point,(n1-1)*n2+j) );
}

void assert_fit_close(void)
{
  const int close[] = { ZEO_NURBS3D_FIT_CLOSE_U, ZEO_NURBS3D_FIT_CLOSE_V };
  const int join[] = { ZEO_NURBS3D_FIT_JOIN_U, ZEO_NURBS3D_FIT_JOIN_V };
  const int size[][4] = { { 10, 8, 3, 2 }, { 1, 8, 0, 3 }, { 5, 4, 3, 3 } /* control points wrap more than once */ };
  zNURBS3D nurbs;
  zVec3DArray point;
  zVec2DArray param;
  int i, k, axis, flag, type, opt, n1;
  double gap, angle, us, ue;
  bool result_close = true, result_join = true;

  for( k=0; k<3; k++ ){
    n1 = size[k][0] == 1 ? 1 : 31;
    create_closed_points( n1, 21, 0.02, &point );
    zVec2DArrayAlloc( &param, zArraySize(&point) );
    for( type=1; type<9; type++ ) /* 0: none, 1: close, 2: join for each axis */
      for( opt=0; opt<=ZM_NURBS_FIT_ALL; opt++ ){
        flag = opt;
        for( axis=0; axis<2; axis++ ){
          i = axis == 0 ? type % 3 : type / 3;
          flag |= i == 1 ? close[axis] : ( i == 2 ? join[axis] : 0 );
        }
        if( ( opt & ZM_NURBS_FIT_KNOT ) &&
            ( ( type / 3 == 1 ) || ( type % 3 == 1 && size[k][0] > 1 ) ) ) continue; /* checked in assert_fit_invalid */
        zNURBS3DAlloc( &nurbs, size[k][0], size[k][1], size[k][2], size[k][3] );
        zNURBS3DKnotScale( &nurbs, 1, -0.3, 0.7 );
        us = zNURBS3DKnotS(&nurbs,1);
        ue = zNURBS3DKnotE(&nurbs,1);
        zNURBS3DChordLengthParam( &nurbs, &point, n1, 21, &param );
        if( zNURBS3DFit( &nurbs, &point, &param, flag, 0, 5 ) < 0 ) result_close = result_join = false;
        if( zNURBS3DKnotS(&nurbs,1) != us || zNURBS3DKnotE(&nurbs,1) != ue ) result_close = false;
        for( axis=size[k][0]==1?1:0; axis<2; axis++ ){
          i = axis == 0 ? type % 3 : type / 3;
          if( i == 0 ) continue;
          seam_gap( &nurbs, axis, &gap, &angle );
          if( i == 1 && ( !( gap < 1.0e-9 ) || !( angle < 1.0e-6 ) ) ){
            eprintf( "close: case %d, type %d, option %d, axis %d: gap = %g, angle = %g\n", k, type, opt, axis, gap, angle );
            result_close = false;
          }
          if( i == 2 && !( gap < 1.0e-9 ) ){
            eprintf( "join: case %d, type %d, option %d, axis %d: gap = %g\n", k, type, opt, axis, gap );
            result_join = false;
          }
        }
        zNURBS3DDestroy( &nurbs );
      }
    zVec3DArrayFree( &point );
    zVec2DArrayFree( &param );
  }
  zAssert( zNURBS3DFit (closed smoothly), result_close );
  zAssert( zNURBS3DFit (joined), result_join );
}

/* a smoothly closed surface is available for the other functions */
void assert_fit_close_torus(void)
{
  zNURBS3D nurbs, copy;
  zVec3DArray point;
  zVec2DArray param;
  zPH3D ph;
  zVec3D p, cp;
  double d, r, dmax = 0;
  int i, ret;
  bool result = true;

  create_closed_points( 41, 31, 0, &point );
  zVec2DArrayAlloc( &param, zArraySize(&point) );
  zNURBS3DAlloc( &nurbs, 15, 13, 3, 3 );
  zNURBS3DChordLengthParam( &nurbs, &point, 41, 31, &param );
  ret = zNURBS3DFit( &nurbs, &point, &param, ZEO_NURBS3D_FIT_CLOSE_U | ZEO_NURBS3D_FIT_CLOSE_V, 0, 0 );
  if( ret != 0 ) result = false;
  for( i=0; i<1000; i++ ){
    zVec3DCreate( &p, zRandF(-3.5,3.5), i % 2 ? zRandF(-3.5,3.5) : zRandF(-1.0e-3,1.0e-3), zRandF(-1.5,1.5) );
    r = sqrt( zSqr(p.c.x) + zSqr(p.c.y) );
    d = sqrt( zSqr( r - 2 ) + zSqr(p.c.z) ) - 1;
    if( d < -0.9 || r < 0.1 ) continue; /* close to the medial axes */
    dmax = zMax( dmax, fabs( zNURBS3DSignedDistFromPoint( &nurbs, &p ) - d ) );
    dmax = zMax( dmax, fabs( zNURBS3DClosest( &nurbs, &p, &cp, NULL, NULL ) - fabs(d) ) );
  }
  if( !( dmax < 5.0e-3 ) ){
    eprintf( "maximum error of distance = %g\n", dmax );
    result = false;
  }
  zNURBS3DSetSlice( &nurbs, 24, 20 );
  if( !zNURBS3DToPH( &nurbs, &ph ) || zPH3DVertNum(&ph) != 24*20 || zPH3DFaceNum(&ph) != 24*20*2 || euler( &ph ) != 0 ) result = false;
  zPH3DDestroy( &ph );
  /* fit again */
  zNURBS3DClone( &nurbs, &copy );
  if( zNURBS3DFit( &nurbs, &point, &param, ZEO_NURBS3D_FIT_CLOSE_U | ZEO_NURBS3D_FIT_CLOSE_V, 0, 0 ) != 0 ||
      !nurbs_equal( &nurbs, &copy, 1.0e-9 ) ) result = false;
  zNURBS3DDestroy( &nurbs );
  zNURBS3DDestroy( &copy );
  zVec3DArrayFree( &point );
  zVec2DArrayFree( &param );
  zAssert( zNURBS3DFit (closed torus), result );
}

/* fixed edges and corners of joined and closed surfaces */
void assert_fit_close_fix(void)
{
  zNURBS3D org, nurbs;
  zVec3DArray point;
  zVec2DArray param;
  int i, j, flag;
  bool result = true;

  create_closed_points( 31, 21, 0.02, &point );
  zVec2DArrayAlloc( &param, zArraySize(&point) );
  for( i=0; i<8; i++ ){
    create_rand( &org, 8, 7, 3, 3 );
    zNURBS3DClone( &org, &nurbs );
    zNURBS3DChordLengthParam( &nurbs, &point, 31, 21, &param );
    flag = ZEO_NURBS3D_FIT_JOIN_U | ZM_NURBS_FIT_WEIGHT;
    if( i & 1 ) flag |= ZEO_NURBS3D_FIT_FIX_EDGE_US;
    if( i & 2 ) flag |= ZEO_NURBS3D_FIT_FIX_EDGE_UE;
    if( i & 4 ) flag |= ZM_NURBS_FIT_FIX_END;
    if( zNURBS3DFit( &nurbs, &point, &param, flag, 0, 5 ) < 0 ) result = false;
    for( j=0; j<7; j++ ){
      if( !zVec3DMatch( zNURBS3DCP(&nurbs,0,j), zNURBS3DCP(&nurbs,7,j) ) || zNURBS3DWeight(&nurbs,0,j) != zNURBS3DWeight(&nurbs,7,j) ) result = false;
      if( ( i & 3 ) && ( !zVec3DMatch( zNURBS3DCP(&nurbs,0,j), zNURBS3DCP(&org,i&1?0:7,j) ) ||
                         zNURBS3DWeight(&nurbs,0,j) != zNURBS3DWeight(&org,i&1?0:7,j) ) ) result = false;
    }
    if( i == 4 && ( !zVec3DMatch( zNURBS3DCP(&nurbs,0,0), zArrayElemNC(&point,0) ) ||
                    !zVec3DMatch( zNURBS3DCP(&nurbs,7,6), zArrayElemNC(&point,20) ) ) ) result = false;
    zNURBS3DDestroy( &nurbs );
    /* an edge along the closed axis is available to be fixed */
    zNURBS3DClone( &org, &nurbs );
    if( zNURBS3DFit( &nurbs, &point, &param, ZEO_NURBS3D_FIT_CLOSE_U | ZEO_NURBS3D_FIT_FIX_EDGE_VS, 0, 0 ) != 0 ) result = false;
    for( j=0; j<8; j++ )
      if( !zVec3DMatch( zNURBS3DCP(&nurbs,j,0), zNURBS3DCP(&org,j%5,0) ) ) result = false;
    zNURBS3DDestroy( &nurbs );
    zNURBS3DDestroy( &org );
  }
  zVec3DArrayFree( &point );
  zVec2DArrayFree( &param );
  zAssert( zNURBS3DFit (closed and fixed), result );
}

/* edges are shrunk to poles in any combination with the other constraints */
void assert_fit_pole(void)
{
  const int pole[2][2] = {
    { ZEO_NURBS3D_FIT_POLE_US, ZEO_NURBS3D_FIT_POLE_UE }, { ZEO_NURBS3D_FIT_POLE_VS, ZEO_NURBS3D_FIT_POLE_VE },
  };
  const int constraint[] = {
    0, ZEO_NURBS3D_FIT_CLOSE_U, ZEO_NURBS3D_FIT_CLOSE_V, ZEO_NURBS3D_FIT_JOIN_U, ZEO_NURBS3D_FIT_JOIN_V,
    ZEO_NURBS3D_FIT_JOIN_U | ZEO_NURBS3D_FIT_JOIN_V, ZEO_NURBS3D_FIT_FIX_EDGE_US, ZM_NURBS_FIT_FIX_END,
  };
  zNURBS3D org, nurbs;
  zVec3DArray point;
  zVec2DArray param;
  zVec3D *cp;
  double w;
  int i, k, axis, side, index[2], flag, ret;
  bool is_available, result = true;

  create_closed_points( 31, 21, 0.02, &point );
  zVec2DArrayAlloc( &param, zArraySize(&point) );
  for( k=0; k<8; k++ )
    for( i=1; i<16; i++ ){
      flag = constraint[k] | ( i % 2 ? ZM_NURBS_FIT_WEIGHT : 0 );
      for( axis=0; axis<2; axis++ )
        for( side=0; side<2; side++ )
          if( i & ( 1 << ( axis*2 + side ) ) ) flag |= pole[axis][side];
      is_available = !( ( constraint[k] == ZEO_NURBS3D_FIT_CLOSE_U && ( i & 3 ) ) || ( constraint[k] == ZEO_NURBS3D_FIT_CLOSE_V && ( i & 12 ) ) );
      create_rand( &org, 8, 7, 3, 2 );
      zNURBS3DClone( &org, &nurbs );
      zNURBS3DChordLengthParam( &nurbs, &point, 31, 21, &param );
      zEchoOff();
      ret = zNURBS3DFit( &nurbs, &point, &param, flag, 0, 3 );
      zEchoOn();
      if( ( ret >= 0 ) != is_available ){
        eprintf( "constraint %x, pole %x: %d returned\n", constraint[k], i, ret );
        result = false;
      }
      if( ret < 0 ){
        if( !nurbs_equal( &org, &nurbs, 0 ) ) result = false;
      } else
        for( axis=0; axis<2; axis++ )
          for( side=0; side<2; side++ ){
            if( !( flag & pole[axis][side] ) ) continue;
            index[axis] = side * ( zNURBS3DCPNum(&nurbs,axis) - 1 );
            index[1-axis] = 0;
            cp = zNURBS3DCP(&nurbs,index[0],index[1]);
            w = zNURBS3DWeight(&nurbs,index[0],index[1]);
            for( ; index[1-axis]<zNURBS3DCPNum(&nurbs,1-axis); index[1-axis]++ )
              if( !zVec3DMatch( cp, zNURBS3DCP(&nurbs,index[0],index[1]) ) || w != zNURBS3DWeight(&nurbs,index[0],index[1]) ) result = false;
          }
      zNURBS3DDestroy( &org );
      zNURBS3DDestroy( &nurbs );
    }
  zVec3DArrayFree( &point );
  zVec2DArrayFree( &param );
  zAssert( zNURBS3DFit (poles), result );
}

void rand_frame(zFrame3D *frame)
{
  zVec3D aa;

  zVec3DCreate( zFrame3DPos(frame), zRandF(-10,10), zRandF(-10,10), zRandF(-10,10) );
  zVec3DCreate( &aa, zRandF(-2,2), zRandF(-2,2), zRandF(-2,2) );
  zMat3DFromAA( zFrame3DAtt(frame), &aa );
}

/* a point scattered on a closed surface: a distorted ball (id = 0) or a box (id = 1) */
void closed_surface_point(int id, zVec3D *p)
{
  const double half[] = { 1, 0.7, 0.5 };
  double s, z, r;
  int i;

  if( id == 0 ){
    z = zRandF(-1,1);
    s = zRandF(-zPI,zPI);
    r = sqrt( 1 - z*z );
    zVec3DCreate( p, r*cos(s), r*sin(s), z );
    zVec3DMulDRC( p, 1 + 0.6*p->c.x*p->c.y + 0.15*z );
    p->c.z *= 1.4;
    return;
  }
  s = zRandF( 0, 0.35 + 0.5 + 0.7 ); /* ratio of areas */
  i = s < 0.35 ? 0 : ( s < 0.85 ? 1 : 2 );
  zVec3DCreate( p, zRandF(-1,1)*half[0], zRandF(-1,1)*half[1], zRandF(-1,1)*half[2] );
  p->e[i] = zRandF(-1,1) < 0 ? -half[i] : half[i];
}

/* closed surfaces are reconstructed only from scattered points */
void assert_fit_closed(void)
{
  const int flag[] = { 0, ZM_NURBS_FIT_KNOT };
  const double tol_rms[] = { 0.01, 0.025 };
  zNURBS3D nurbs;
  zVec3DArray point;
  zFrame3D frame;
  zVec3D p, cp;
  zBox3D box;
  double scale, e, out;
  int i, j, id;
  bool result = true;

  zVec3DArrayAlloc( &point, 1500 );
  for( id=0; id<2; id++ ){
    scale = pow( 10, zRandF(-2,2) );
    rand_frame( &frame );
    for( i=0; i<1500; i++ ){
      closed_surface_point( id, zArrayElemNC(&point,i) );
      zVec3DMulDRC( zArrayElemNC(&point,i), scale );
    }
    perturb_points( &point, 0.005*scale );
    for( i=0; i<1500; i++ ) zXform3DDRC( &frame, zArrayElemNC(&point,i) );
    zNURBS3DAlloc( &nurbs, 14, 12, 3, 3 );
    if( zNURBS3DFitClosed( &nurbs, &point, flag[id], 0, 30 ) < 0 ) result = false;
    for( e=0, i=0; i<100; i++ ){ /* other points on the surface */
      closed_surface_point( id, &p );
      zVec3DMulDRC( &p, scale );
      zXform3DDRC( &frame, &p );
      e += zSqr( zNURBS3DClosest( &nurbs, &p, &cp, NULL, NULL ) );
    }
    e = sqrt( e / 100 ) / scale;
    /* the surface does not stick out, and the normal vectors are outward */
    zBox3DCreateAlign( &box, ZVEC3DZERO, 2, 1.4, 1 );
    for( out=0, i=0; i<=40; i++ )
      for( j=0; j<=40; j++ ){
        zNURBS3DVec( &nurbs, zNURBS3DKnotS(&nurbs,0) + ( zNURBS3DKnotE(&nurbs,0) - zNURBS3DKnotS(&nurbs,0) ) * i / 40,
          zNURBS3DKnotS(&nurbs,1) + ( zNURBS3DKnotE(&nurbs,1) - zNURBS3DKnotS(&nurbs,1) ) * j / 40, &p );
        zXform3DInv( &frame, &p, &cp );
        zVec3DDivDRC( &cp, scale );
        out = zMax( out, id == 0 ? zVec3DNorm(&cp) - 2 : fabs( zBox3DSignedDistFromPoint( &box, &cp ) ) );
      }
    if( !( e < tol_rms[id] ) || !( out < 0.2 ) || !( zNURBS3DSignedDistFromPoint( &nurbs, zFrame3DPos(&frame) ) < 0 ) ){
      eprintf( "case %d: error = %g, excess = %g\n", id, e, out );
      result = false;
    }
    zNURBS3DDestroy( &nurbs );
  }
  zVec3DArrayFree( &point );
  zAssert( zNURBS3DFitClosed, result );
}

/* a point scattered on an open surface: a wavy sheet (id = 0), a saddle with a round outline (id = 1),
 * or a sphere of radius 1 without a cap (id = 2) */
void open_surface_point(int id, zVec3D *p)
{
  double r, th;

  if( id == 0 ){
    zVec3DCreate( p, zRandF(-1,1), zRandF(-0.75,0.75), 0 );
    p->c.z = 0.2*sin(zPI*p->c.x)*cos(2*p->c.y);
    return;
  }
  th = zRandF(-zPI,zPI);
  if( id == 1 ){
    r = sqrt( zRandF(0,1) );
    zVec3DCreate( p, r*cos(th), 0.6*r*sin(th), 0 );
    p->c.z = 0.5*zSqr(p->c.x) - zSqr(p->c.y);
    return;
  }
  p->c.z = zRandF(-0.5,1);
  r = sqrt( 1 - zSqr(p->c.z) );
  p->c.x = r * cos(th);
  p->c.y = r * sin(th);
}

/* how much a point is off from the surface by open_surface_point() */
double open_surface_error(int id, const zVec3D *p)
{
  double e, r;

  switch( id ){
  case 0:
    e = fabs( p->c.z - 0.2*sin(zPI*p->c.x)*cos(2*p->c.y) );
    return zMax3( e, fabs(p->c.x) - 1, fabs(p->c.y) - 0.75 );
  case 1:
    e = fabs( p->c.z - 0.5*zSqr(p->c.x) + zSqr(p->c.y) );
    r = sqrt( zSqr(p->c.x) + zSqr(p->c.y/0.6) );
    return zMax( e, r - 1 );
  default:
    return zMax( fabs( zVec3DNorm(p) - 1 ), -0.5 - p->c.z );
  }
}

/* open surfaces are reconstructed only from scattered points */
void assert_fit_open(void)
{
  zNURBS3D nurbs;
  zVec3DArray point;
  zFrame3D frame;
  zVec3D p, cp;
  double scale, e, out;
  int i, j, id;
  bool result = true;

  zVec3DArrayAlloc( &point, 1500 );
  for( id=0; id<3; id++ ){
    scale = pow( 10, zRandF(-2,2) );
    rand_frame( &frame );
    for( i=0; i<1500; i++ ){
      open_surface_point( id, zArrayElemNC(&point,i) );
      zVec3DMulDRC( zArrayElemNC(&point,i), scale );
    }
    perturb_points( &point, 0.005*scale );
    for( i=0; i<1500; i++ ) zXform3DDRC( &frame, zArrayElemNC(&point,i) );
    zNURBS3DAlloc( &nurbs, 14, 12, 3, 3 );
    if( zNURBS3DFitOpen( &nurbs, &point, 0, 0, 30 ) < 0 ) result = false;
    for( e=0, i=0; i<100; i++ ){ /* other points on the surface */
      open_surface_point( id, &p );
      zVec3DMulDRC( &p, scale );
      zXform3DDRC( &frame, &p );
      e += zSqr( zNURBS3DClosest( &nurbs, &p, &cp, NULL, NULL ) );
    }
    e = sqrt( e / 100 ) / scale;
    for( out=0, i=0; i<=40; i++ ) /* the surface does not stick out */
      for( j=0; j<=40; j++ ){
        zNURBS3DVec( &nurbs, zNURBS3DKnotS(&nurbs,0) + ( zNURBS3DKnotE(&nurbs,0) - zNURBS3DKnotS(&nurbs,0) ) * i / 40,
          zNURBS3DKnotS(&nurbs,1) + ( zNURBS3DKnotE(&nurbs,1) - zNURBS3DKnotS(&nurbs,1) ) * j / 40, &p );
        zXform3DInv( &frame, &p, &cp );
        zVec3DDivDRC( &cp, scale );
        out = zMax( out, open_surface_error( id, &cp ) );
      }
    if( !( e < 0.02 ) || !( out < 0.2 ) ){
      eprintf( "case %d: error = %g, excess = %g\n", id, e, out );
      result = false;
    }
    zNURBS3DDestroy( &nurbs );
  }
  /* points exactly on a plane */
  rand_frame( &frame );
  for( i=0; i<1500; i++ ){
    zVec3DCreate( &p, zRandF(-1,1), zRandF(-1,1), 0 );
    zXform3D( &frame, &p, zArrayElemNC(&point,i) );
  }
  zNURBS3DAlloc( &nurbs, 6, 5, 3, 3 );
  if( zNURBS3DFitOpen( &nurbs, &point, ZM_NURBS_FIT_KNOT, 0, 5 ) < 0 ) result = false;
  for( i=0; i<6; i++ )
    for( j=0; j<5; j++ ){
      zXform3DInv( &frame, zNURBS3DCP(&nurbs,i,j), &p );
      if( !zIsTol( p.c.z, 1.0e-3 ) ) result = false; /* not exact during iterations */
    }
  zNURBS3DDestroy( &nurbs );
  zVec3DArrayFree( &point );
  zAssert( zNURBS3DFitOpen, result );
}

/* settings of a fitter */
void assert_fitter(void)
{
  zNURBS3DFitter fitter;
  zNURBS3D nurbs[4];
  zVec3DArray point;
  zVec2DArray param;
  double d[4];
  int i, j, k;
  bool result = true;

  create_closed_points( 31, 21, 0.05, &point );
  zVec2DArrayAlloc( &param, zArraySize(&point) );
  zNURBS3DFitterInit( &fitter );
  for( k=0; k<4; k++ ){
    zNURBS3DAlloc( &nurbs[k], 8, 7, 3, 2 );
    zNURBS3DChordLengthParam( &nurbs[k], &point, 31, 21, &param );
    if( k > 0 ) zNURBS3DFitterSetRegCoeff( &fitter, k == 1 ? 0 : ( k == 2 ? 1.0e-2 : 1.0e2 ) );
    if( zNURBS3DFitterSolve( &fitter, &nurbs[k], &point, &param ) != 0 ) result = false;
    for( d[k]=0, i=0; i<8; i++ ) /* second-order differences of the control points */
      for( j=1; j<6; j++ )
        d[k] += zSqr( zNURBS3DCP(&nurbs[k],i,j-1)->c.z - 2*zNURBS3DCP(&nurbs[k],i,j)->c.z + zNURBS3DCP(&nurbs[k],i,j+1)->c.z );
  }
  if( !nurbs_equal( &nurbs[0], &nurbs[1], 0 ) || !( d[1] > d[2] ) || !( d[2] > d[3] ) ) result = false;
  zNURBS3DFit( &nurbs[1], &point, &param, 0, 0, 0 );
  if( !nurbs_equal( &nurbs[0], &nurbs[1], 1.0e-12 ) ) result = false;
  /* the number of iterations and the other flags */
  zNURBS3DFitterInit( &fitter );
  zNURBS3DFitterSetFlag( &fitter, ZM_NURBS_FIT_PARAM );
  zNURBS3DFitterSetTol( &fitter, 1.0e-12 );
  zNURBS3DFitterSetIter( &fitter, 2 );
  if( zNURBS3DFitterSolve( &fitter, &nurbs[0], &point, &param ) != 2 ) result = false;
  for( k=0; k<4; k++ ) zNURBS3DDestroy( &nurbs[k] );
  zVec3DArrayFree( &point );
  zVec2DArrayFree( &param );
  zAssert( zNURBS3DFitter, result );
}

/* nothing is modified if it fails */
void assert_fit_scatter_invalid(void)
{
  zNURBS3DFitter fitter;
  zNURBS3D nurbs, org, curve;
  zVec3DArray point, empty;
  int i;
  bool result = true;

  zVec3DArrayAlloc( &point, 300 );
  for( i=0; i<300; i++ ) closed_surface_point( 0, zArrayElemNC(&point,i) );
  zArrayInit( &empty );
  create_rand( &org, 8, 7, 3, 2 );
  create_rand( &curve, 1, 7, 0, 3 );
  zNURBS3DClone( &org, &nurbs );
  zNURBS3DFitterInit( &fitter );
  zNURBS3DFitterSetRegCoeff( &fitter, HUGE_VAL );
  zEchoOff();
  if( zNURBS3DFitClosed( &nurbs, &empty, 0, 0, 0 ) != -1 || zNURBS3DFitClosed( &curve, &point, 0, 0, 0 ) != -1 ||
      zNURBS3DFitterSolveClosed( &fitter, &nurbs, &point ) != -1 ) result = false;
  if( zNURBS3DFitOpen( &nurbs, &empty, 0, 0, 0 ) != -1 || zNURBS3DFitOpen( &curve, &point, 0, 0, 0 ) != -1 ||
      zNURBS3DFitterSolveOpen( &fitter, &nurbs, &point ) != -1 ) result = false;
  for( i=0; i<300; i++ ) zArrayElemNC(&point,i)->c.z = 0;
  if( zNURBS3DFitClosed( &nurbs, &point, 0, 0, 0 ) != -1 ) result = false; /* on a plane */
  for( i=0; i<300; i++ ) zArrayElemNC(&point,i)->c.y = 0;
  if( zNURBS3DFitOpen( &nurbs, &point, 0, 0, 0 ) != -1 ) result = false; /* on a line */
  for( i=0; i<300; i++ ) closed_surface_point( 0, zArrayElemNC(&point,i) );
  if( !nurbs_equal( &org, &nurbs, 0 ) ) result = false;
  zNURBS3DSetKnot( &nurbs, 1, 0, -1 );
  zNURBS3DSetKnot( &org, 1, 0, -1 );
  if( zNURBS3DFitClosed( &nurbs, &point, 0, 0, 0 ) != -1 ) result = false;
  if( !nurbs_equal( &org, &nurbs, 0 ) ) result = false;
  zNURBS3DDestroy( &nurbs );
  if( zNURBS3DFitClosed( &nurbs, &point, 0, 0, 0 ) != -1 || zNURBS3DFitOpen( &nurbs, &point, 0, 0, 0 ) != -1 ) result = false;
  zEchoOn();
  zNURBS3DDestroy( &org );
  zNURBS3DDestroy( &curve );
  zVec3DArrayFree( &point );
  zAssert( zNURBS3DFitClosed + zNURBS3DFitOpen (invalid cases), result );
}

/* nothing is modified if it fails */
void assert_fit_invalid(void)
{
  zNURBS3D org, nurbs, empty;
  zVec3DArray point, point_empty;
  zVec2DArray param, param_org, param_short;
  zVec2D t;
  int k;
  bool result = true;

  create_rand( &org, 5, 6, 2, 3 );
  sample_points( &org, 300, &point, &param );
  perturb_points( &point, 0.1 );
  zArrayInit( &point_empty );
  zVec2DArrayAlloc( &param_org, 300 );
  memcpy( zArrayBuf(&param_org), zArrayBuf(&param), sizeof(zVec2D)*300 );
  zVec2DArrayAlloc( &param_short, 299 );
  zNURBS3DInit( &empty );
  zNURBS3DClone( &org, &nurbs );
  zEchoOff();
  if( zNURBS3DFit( &empty, &point, &param, 0, 0, 0 ) != -1 || zNURBS3DFit( &nurbs, &point_empty, NULL, 0, 0, 0 ) != -1 ||
      zNURBS3DFit( &nurbs, &point, NULL, 0, 0, 0 ) != -1 || zNURBS3DFit( &nurbs, &point, &param_short, 0, 0, 0 ) != -1 ) result = false;
  for( k=0; k<2; k++ ){ /* out of range */
    t = *zArrayElemNC(&param,100);
    zArrayElemNC(&param,100)->e[k] = zNURBS3DKnotE(&org,k) + 0.1;
    if( zNURBS3DFit( &nurbs, &point, &param, ZM_NURBS_FIT_ALL, 0, 0 ) != -1 ) result = false;
    *zArrayElemNC(&param,100) = t;
  }
  t = *zArrayElemNC(&param,3); /* no points at a corner */
  zArrayElemNC(&param,3)->c.x -= 0.1;
  if( zNURBS3DFit( &nurbs, &point, &param, ZM_NURBS_FIT_ALL | ZM_NURBS_FIT_FIX_END, 0, 0 ) != -1 ) result = false;
  *zArrayElemNC(&param,3) = t;
  /* constraints that conflict with a smooth seam */
  if( zNURBS3DFit( &nurbs, &point, &param, ZEO_NURBS3D_FIT_CLOSE_U | ZM_NURBS_FIT_KNOT, 0, 0 ) != -1 ||
      zNURBS3DFit( &nurbs, &point, &param, ZEO_NURBS3D_FIT_CLOSE_V | ZM_NURBS_FIT_ALL, 0, 0 ) != -1 ||
      zNURBS3DFit( &nurbs, &point, &param, ZEO_NURBS3D_FIT_CLOSE_U | ZM_NURBS_FIT_FIX_END, 0, 0 ) != -1 ||
      zNURBS3DFit( &nurbs, &point, &param, ZEO_NURBS3D_FIT_CLOSE_V | ZEO_NURBS3D_FIT_FIX_EDGE_VE, 0, 0 ) != -1 ) result = false;
  if( !nurbs_equal( &org, &nurbs, 0 ) ) result = false;
  zNURBS3DSetKnot( &nurbs, 1, 0, -1 ); /* unclamped only at the start of v */
  zNURBS3DSetKnot( &org, 1, 0, -1 );
  if( zNURBS3DFit( &nurbs, &point, &param, ZM_NURBS_FIT_FIX_END, 0, 0 ) != -1 ||
      zNURBS3DFit( &nurbs, &point, &param, ZEO_NURBS3D_FIT_FIX_EDGE_VS, 0, 0 ) != -1 ||
      zNURBS3DFit( &nurbs, &point, &param, ZEO_NURBS3D_FIT_JOIN_V, 0, 0 ) != -1 ||
      zNURBS3DFit( &nurbs, &point, &param, ZEO_NURBS3D_FIT_POLE_VS, 0, 0 ) != -1 ) result = false;
  zEchoOn();
  if( !nurbs_equal( &org, &nurbs, 0 ) || memcmp( zArrayBuf(&param), zArrayBuf(&param_org), sizeof(zVec2D)*300 ) != 0 ) result = false;
  if( zNURBS3DFit( &nurbs, &point, &param, ZEO_NURBS3D_FIT_FIX_EDGE_US | ZEO_NURBS3D_FIT_FIX_EDGE_UE | ZEO_NURBS3D_FIT_FIX_EDGE_VE, 0, 0 ) != 0 ) result = false;
  zNURBS3DDestroy( &org );
  zNURBS3DDestroy( &nurbs );
  zVec3DArrayFree( &point );
  zVec2DArrayFree( &param );
  zVec2DArrayFree( &param_org );
  zVec2DArrayFree( &param_short );
  zAssert( zNURBS3DFit (invalid cases), result );
}

int main(void)
{
  zRandInit();
  assert_alloc();
  assert_tspace();
  assert_clone_xform();
  assert_mirror();
  assert_closed();
  assert_signed_dist_pole();
  assert_to_ph_merge();
  assert_chord_length_param();
  assert_fit_exact();
  assert_fit_flag();
  assert_fit_fix();
  assert_fit_grid();
  assert_fit_curve();
  assert_fit_close();
  assert_fit_close_torus();
  assert_fit_close_fix();
  assert_fit_pole();
  assert_fitter();
  assert_fit_closed();
  assert_fit_open();
  assert_fit_scatter_invalid();
  assert_fit_invalid();
  assert_insert_knot();
  assert_delete_knot();
  assert_insert_delete_knot_curve();
  assert_insert_delete_knot_closed();
  assert_insert_delete_knot_invalid();
  assert_ztk();
  assert_empty();
  return 0;
}
