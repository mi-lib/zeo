#include <zeo/zeo.h>

#define N 100

/* volume of a polyhedron, which is computed with respect to the first vertex to avoid cancellation.
 * The polyhedron is not modified, since it may be used afterward. */
double volume_ph(const zPH3D *ph)
{
  double v = 0;
  int i;

  for( i=0; i<zPH3DFaceNum(ph); i++ )
    v += zTri3DConeVolume( zPH3DFace(ph,i), zPH3DVert(ph,0) );
  return v;
}

/* Euler characteristic of a closed triangulated polyhedron. */
int ph_euler_characteristic(zPH3D *ph)
{
  return zPH3DVertNum(ph) - 3 * zPH3DFaceNum(ph) / 2 + zPH3DFaceNum(ph);
}

/* a box [lo,hi] rotated by r, translated by offset and scaled by scale. */
void create_box_ph(zPH3D *ph, zVec3D *lo, zVec3D *hi, zMat3D *r, double offset, double scale)
{
  zVec3D v[8];
  zVec3DData data;
  int i;

  for( i=0; i<8; i++ ){
    zVec3DCreate( &v[i], i & 1 ? hi->c.x : lo->c.x, i & 2 ? hi->c.y : lo->c.y, i & 4 ? hi->c.z : lo->c.z );
    zMulMat3DVec3DDRC( r, &v[i] );
    zVec3DCreate( &v[i], ( v[i].c.x + offset ) * scale, ( v[i].c.y - offset ) * scale, ( v[i].c.z + offset ) * scale );
  }
  zVec3DDataAssignArrayDirect( &data, v, 8 );
  zVec3DDataConvexHull( &data, ph );
  zVec3DDataDestroy( &data );
}

/* a cell complex whose universe includes two polyhedra, and the solid of which is the first one. */
zCC3D *create_cc(zCC3D *cc, zPH3D *ph1, zPH3D *ph2)
{
  zAABox3D b1, b2, box;
  double d;

  zPH3DAABB( ph1, &b1 );
  zPH3DAABB( ph2, &b2 );
  zVec3DCreate( &box.min, zMin(b1.min.c.x,b2.min.c.x), zMin(b1.min.c.y,b2.min.c.y), zMin(b1.min.c.z,b2.min.c.z) );
  zVec3DCreate( &box.max, zMax(b1.max.c.x,b2.max.c.x), zMax(b1.max.c.y,b2.max.c.y), zMax(b1.max.c.z,b2.max.c.z) );
  d = zMax3( box.max.c.x - box.min.c.x, box.max.c.y - box.min.c.y, box.max.c.z - box.min.c.z );
  box.min.c.x -= d; box.min.c.y -= d; box.min.c.z -= d;
  box.max.c.x += d; box.max.c.y += d; box.max.c.z += d;
  if( !zCC3DCreate( cc, &box ) ) return NULL;
  if( !zCC3DMerge( cc, ph1 ) ){
    zCC3DDestroy( cc );
    return NULL;
  }
  return cc;
}

/* check the result of an operation: the cell complex is consistent, the boundary is closed, and
 * the volume is as expected. */
bool check_result(zCC3D *cc, double v_expected, double tol)
{
  zPH3D ph;
  bool ret = true;

  if( !zCC3DCheck( cc ) ) return false;
  if( !zCC3DToPH3D( cc, &ph ) ) return zIsTol( v_expected, tol );
  if( !zPH3DIsClosed( &ph ) || !zIsTol( volume_ph( &ph ) - v_expected, tol ) ) ret = false;
  zPH3DDestroy( &ph );
  return ret;
}

void assert_cc3d_create(void)
{
  zCC3D cc;
  zPH3D ph;
  zAABox3D box;
  zVec3D lo, hi;
  zMat3D r;

  zAABox3DCreate( &box, -1, -2, -3, 1, 2, 3 );
  zCC3DCreate( &cc, &box );
  zAssert( zCC3DCreate, zCC3DCellNum(&cc) == 1 && !zCC3DCellIsSolid(&cc,0) && zCC3DCheck( &cc ) && !zCC3DToPH3D( &cc, &ph ) );
  zCC3DDestroy( &cc );

  zVec3DCreate( &lo, 0, 0, 0 );
  zVec3DCreate( &hi, 1, 2, 3 );
  zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
  create_box_ph( &ph, &lo, &hi, &r, 0, 1 );
  zCC3DFromPH3D( &cc, &ph );
  zAssert( zCC3DFromPH3D + zCC3DToPH3D, check_result( &cc, 6, 1.0e-12 ) );
  zCC3DDestroy( &cc );
  zPH3DDestroy( &ph );
}

/* cut of a unit box rotated by r by a plane perpendicular to the rotated x-axis. */
void assert_cc3d_cut(void)
{
  zCC3D cc;
  zPH3D ph;
  zVec3D lo, hi, p, n;
  zMat3D r;
  zPlane3D plane;
  double x, scale;
  int i;
  bool result[3] = { true, true, true };

  zVec3DCreate( &lo, 0, 0, 0 );
  zVec3DCreate( &hi, 1, 1, 1 );
  for( i=0; i<N; i++ ){
    scale = pow( 10, zRandF(-6,6) );
    zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
    create_box_ph( &ph, &lo, &hi, &r, 0, scale );
    zCC3DFromPH3D( &cc, &ph );
    x = zRandF(0.01,0.99);
    zVec3DCreate( &p, x * scale, 0, 0 );
    zMulMat3DVec3DDRC( &r, &p );
    zVec3DCopy( &r.v[0], &n );
    zPlane3DCreate( &plane, &p, &n );
    if( !zCC3DCutByPlane3D( &cc, &plane ) || !check_result( &cc, x * scale*scale*scale, 1.0e-12 * scale*scale*scale ) ) result[0] = false;
    zVec3DMul( &r.v[0], -2 * scale, &p );
    zPlane3DCreate( &plane, &p, &n );
    if( !zCC3DCutByPlane3D( &cc, &plane ) || check_result( &cc, 0, 0 ) == false ) result[2] = false;
    zCC3DDestroy( &cc );
    /* a plane apart from the box */
    zCC3DFromPH3D( &cc, &ph );
    zVec3DMul( &r.v[0], 2 * scale, &p );
    zPlane3DCreate( &plane, &p, &n );
    if( !zCC3DCutByPlane3D( &cc, &plane ) || !check_result( &cc, scale*scale*scale, 1.0e-12 * scale*scale*scale ) ) result[1] = false;
    zCC3DDestroy( &cc );
    zPH3DDestroy( &ph );
  }
  zAssert( zCC3DCutByPlane3D (box), result[0] );
  zAssert( zCC3DCutByPlane3D (plane apart from the solid), result[1] );
  zAssert( zCC3DCutByPlane3D (plane removing the solid), result[2] );
}

/* operations on a unit box and the one shifted, which are rotated, translated and scaled. The
 * volume of the intersection is the product of the overlaps along the axes. The cases of thin
 * intersections, shared face planes, identical boxes and touching boxes are tested. */
void assert_cc3d_box(void)
{
  zCC3D cc;
  zPH3D ph1, ph2;
  zVec3D lo, hi, lo2, hi2, shift;
  zMat3D r;
  double scale, offset, vi, v3, tol;
  int i, k;
  bool result[5][3];

  zVec3DCreate( &lo, 0, 0, 0 );
  zVec3DCreate( &hi, 1, 1, 1 );
  for( k=0; k<5; k++ ){
    result[k][0] = result[k][1] = result[k][2] = true;
    for( i=0; i<N; i++ ){
      scale = pow( 10, zRandF(-6,6) );
      offset = i % 2 ? 1.0e3 : 0;
      zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
      zVec3DCreate( &shift, zRandF(-0.5,0.5), zRandF(-0.5,0.5), zRandF(-0.5,0.5) );
      switch( k ){
      case 1: shift.c.x = 1 - pow( 10, zRandF(-9,-3) ); break;
      case 2: shift.c.y = 0; break;
      case 3: zVec3DZero( &shift ); break;
      case 4: shift.c.x = 1; break;
      default: ;
      }
      zVec3DAdd( &lo, &shift, &lo2 );
      zVec3DAdd( &hi, &shift, &hi2 );
      create_box_ph( &ph1, &lo, &hi, &r, offset, scale );
      create_box_ph( &ph2, &lo2, &hi2, &r, offset, scale );
      vi = ( 1 - fabs( shift.c.x ) ) * ( 1 - fabs( shift.c.y ) ) * ( 1 - fabs( shift.c.z ) );
      v3 = scale * scale * scale;
      /* the error is proportional to the rounding errors of the coordinates of the vertices */
      tol = 1.0e-9 * ( 1 + offset ) * v3;
      if( !create_cc( &cc, &ph1, &ph2 ) || !zCC3DIntersect( &cc, &ph2 ) || !check_result( &cc, vi * v3, tol ) ) result[k][0] = false;
      zCC3DDestroy( &cc );
      if( !create_cc( &cc, &ph1, &ph2 ) || !zCC3DSubtract( &cc, &ph2 ) || !check_result( &cc, ( 1 - vi ) * v3, tol ) ) result[k][1] = false;
      zCC3DDestroy( &cc );
      if( !create_cc( &cc, &ph1, &ph2 ) || !zCC3DMerge( &cc, &ph2 ) || !check_result( &cc, ( 2 - vi ) * v3, tol ) ) result[k][2] = false;
      zCC3DDestroy( &cc );
      zPH3DDestroy( &ph1 );
      zPH3DDestroy( &ph2 );
    }
  }
  zAssert( zCC3DIntersect (boxes), result[0][0] );
  zAssert( zCC3DSubtract (boxes), result[0][1] );
  zAssert( zCC3DMerge (boxes), result[0][2] );
  zAssert( zCC3DIntersect (thin intersection of boxes), result[1][0] );
  zAssert( zCC3DSubtract (thin intersection of boxes), result[1][1] );
  zAssert( zCC3DMerge (thin intersection of boxes), result[1][2] );
  zAssert( zCC3DIntersect (boxes with shared face planes), result[2][0] );
  zAssert( zCC3DSubtract (boxes with shared face planes), result[2][1] );
  zAssert( zCC3DMerge (boxes with shared face planes), result[2][2] );
  zAssert( zCC3DIntersect (identical boxes), result[3][0] );
  zAssert( zCC3DSubtract (identical boxes), result[3][1] );
  zAssert( zCC3DMerge (identical boxes), result[3][2] );
  zAssert( zCC3DIntersect (touching boxes), result[4][0] );
  zAssert( zCC3DSubtract (touching boxes), result[4][1] );
  zAssert( zCC3DMerge (touching boxes), result[4][2] );
}

/* a convex hull of random points. */
void create_random_ph(zPH3D *ph, double offset, double scale)
{
  zVec3D v[100];
  zVec3DData data;
  int i;

  for( i=0; i<100; i++ ){
    zVec3DCreatePolar( &v[i], zRandF(0.5,1), zRandF(0,zPI), zRandF(-zPI,zPI) );
    v[i].c.x += offset; v[i].c.y += offset; v[i].c.z += offset;
    zVec3DMulDRC( &v[i], scale );
  }
  zVec3DDataAssignArrayDirect( &data, v, 100 );
  zVec3DDataConvexHull( &data, ph );
  zVec3DDataDestroy( &data );
}

/* operations on random convex polyhedra compared with the intersection computed by zIntersectPH3D.
 * The tolerance of the volume is loose for the same reason with the test of zIntersectPH3D. */
void assert_cc3d_random(void)
{
  zCC3D cc;
  zPH3D ph1, ph2, ph;
  double scale, v1, v2, vi, v3;
  int i;
  bool result[3] = { true, true, true };

  for( i=0; i<N/2; i++ ){
    scale = pow( 10, zRandF(-4,4) );
    create_random_ph( &ph1, 0, scale );
    create_random_ph( &ph2, zRandF(0,0.8), scale );
    v1 = volume_ph( &ph1 );
    v2 = volume_ph( &ph2 );
    if( zIntersectPH3D( &ph1, &ph2, &ph ) ){
      vi = volume_ph( &ph );
      zPH3DDestroy( &ph );
    } else
      vi = 0;
    v3 = scale * scale * scale;
    if( !create_cc( &cc, &ph1, &ph2 ) || !zCC3DIntersect( &cc, &ph2 ) || !check_result( &cc, vi, 1.0e-6 * v3 ) ) result[0] = false;
    zCC3DDestroy( &cc );
    if( !create_cc( &cc, &ph1, &ph2 ) || !zCC3DSubtract( &cc, &ph2 ) || !check_result( &cc, v1 - vi, 1.0e-6 * v3 ) ) result[1] = false;
    zCC3DDestroy( &cc );
    if( !create_cc( &cc, &ph1, &ph2 ) || !zCC3DMerge( &cc, &ph2 ) || !check_result( &cc, v1 + v2 - vi, 1.0e-6 * v3 ) ) result[2] = false;
    zCC3DDestroy( &cc );
    zPH3DDestroy( &ph1 );
    zPH3DDestroy( &ph2 );
  }
  zAssert( zCC3DIntersect (random polyhedra), result[0] );
  zAssert( zCC3DSubtract (random polyhedra), result[1] );
  zAssert( zCC3DMerge (random polyhedra), result[2] );
}

/* a case of two random convex polyhedra, in which a vertex left within the tolerance in front of
 * a plane by a cut made a numerical dent, and stopped the ascent to the farthest vertex from the
 * next plane. The three face normals of the first polyhedron are those computed before it was
 * translated, which differ from those of the convex hull in the last bits. */
void assert_cc3d_intersect_dent(void)
{
  double p1[][3] = {
    { 0.0, 0.0, 0.0 },
    { -0.012197985274450367, 0.01715025304434764, -0.020791156037619253 },
    { -0.026471736463801143, 0.010879238063294043, -0.03461663995797048 },
    { 0.0036744392958150177, 0.015561545401793431, -0.011821041039547155 },
    { 0.010957738941783268, 0.0218250599121117, -0.02860954756792262 },
    { -0.026724031679574958, -0.023443586826830377, -0.0354673993923019 },
    { -0.008349525126247608, -0.04896153493162067, -0.02286871930532574 },
    { -0.018604452213500166, -0.022562423657661576, -0.021223145382102668 },
    { -0.029760258051191434, -0.0034746762233947327, -0.0362417262914419 },
    { -0.016476562580328164, -0.0018037898598094303, -0.06979578159302599 },
    { -0.029538309010444887, -0.022777491063088375, -0.049554538184313414 },
    { -0.02888431376796943, -0.014672796115288801, -0.03839755111742833 },
    { -0.022625424821503454, -0.02894960156327815, -0.06383345627695117 },
    { -0.013773078509990737, -0.0178611451690035, -0.07054658583366943 },
    { -0.01024079593961413, -0.033241522480252764, -0.0705096195102203 },
    { -0.018877374934907137, -0.042906302260695944, -0.043694405044031395 },
    { 0.006302803486333935, -0.05175215946120049, -0.04982982421743022 },
    { -0.013347907894215938, -0.042170134464351514, -0.05453683433501215 },
    { -0.014298346004659599, -0.04023161848947569, -0.056684398602065825 },
    { 0.0003424590446500725, 0.020023659859600508, -0.05513916212005962 },
    { 0.037369597172380115, -0.006738705860093303, -0.03392924494713876 },
    { 0.03622909228424141, -0.02770590381750293, -0.03216155928146592 },
    { 0.027181116991828756, -0.022552152124231745, -0.06420810460532371 },
    { 0.020823618884395392, 0.014296047881053795, -0.03632372398449782 },
    { 0.033016876841157956, -0.006900421144289959, -0.04847917043423616 },
    { 0.031677901633524, -0.005135247957777056, -0.048362533024414754 },
    { 0.01172527098294723, -0.005833521179830213, -0.0013658299873660282 },
    { 0.010738185028403235, -0.01336453893801756, 0.0003349438405741076 },
    { 0.015573465482040106, -0.021807890097126664, -0.006908782254232509 },
    { -0.0008667930133224233, -0.01936898559400268, -0.003802494601871105 },
    { -0.006508371713788124, -0.015485984852658483, -0.008372098441864106 },
    { -0.007532841176811437, -0.029283489685619758, -0.013267010230048715 },
    { 0.021975438980159783, -0.002663855355282482, -0.012963973490231376 },
    { 0.009886284241829335, -0.0017272921131059413, -0.0686603547012021 },
    { -0.001471027866137068, -0.0008109695578349275, -0.07026767634868325 },
    { 0.0034213895580964475, -0.021515130074961298, -0.0745974426683956 },
    { 0.006750204599996654, 0.01130796974388256, -0.0578974191893028 },
    { 0.02123944360938399, -0.04403945036689014, -0.045971678173328735 },
    { -0.0012933075659654534, -0.04627299413978478, -0.02109018808934303 },
    { 0.011421015020576493, -0.03231906069258138, -0.015497458213156179 }
  };
  double p2[][3] = {
    { 0.0, 0.0, 0.0 },
    { 0.008340129856588899, 0.005063041547538914, 0.0012465317397992587 },
    { 0.00830369952364809, -0.004652065817769141, -0.014512988613050896 },
    { -0.002174581127572722, -0.021463490044244853, 0.02067292681577166 },
    { -0.006454131990034633, -0.013647342403718739, -0.0018825010524722852 },
    { -0.01419472425720886, -0.04081016303242847, -0.020151638043821224 },
    { 0.01725747596437892, -0.03240491825150032, -0.04444579186969951 },
    { 0.008200241799851186, -0.04467674599581366, -0.03503626507514167 },
    { 0.0033278255431939824, -0.011296762669501137, -0.017815471635302692 },
    { 0.0031515646789664273, -0.052508141022447594, 0.01618986290309901 },
    { 0.011491091872162604, -0.06500463855540882, 0.00029315660663398885 },
    { 0.023971381040840865, -0.05977706103016698, -0.029356206863929014 },
    { 0.030346260716599762, -0.06074723885177319, -0.019891011887848725 },
    { 0.04983610875139867, -0.04867815357995243, -0.02221075714798134 },
    { 0.018674794172660394, -0.04730835061935834, -0.03889955332872829 },
    { 0.02845856982221739, -0.049636344948271564, -0.03811215526628764 },
    { 0.04633914878270835, -0.020845544319372702, -0.03376115847155019 },
    { 0.021661700861997705, -0.028450783312597164, -0.04391943930630629 },
    { 0.03459114263389193, -0.005496036072402059, -0.021965636350016856 },
    { 0.03835530822218104, 0.007901484439705939, -0.006746899758791475 },
    { 0.02767843279573023, 0.0023398444908117946, -0.014056166259975262 },
    { 0.014647969479360284, -0.020549600220928922, -0.036057944498933965 },
    { 0.04898791627173582, -0.01703641088719396, -0.023411624950057205 },
    { 0.038551305237751146, 0.002333043059062609, 0.004277892105500329 },
    { 0.05038284169989707, -0.01101868517984534, 0.01301162124078658 },
    { 0.007111230566376112, -0.00711234681134159, 0.02369588953483784 },
    { 0.018158451919100788, -0.02642503494742744, 0.03206090873443813 },
    { 0.022256092996974543, -0.04886962905096854, 0.020880931132442694 },
    { 0.03374039361946206, -0.03198547023874587, 0.02890411206363786 },
    { 0.015484763291429945, -0.0055813856236395995, 0.020229596506972147 },
    { 0.0031627155908439068, -0.006915717688236553, 0.01798318501075711 },
    { 0.042288683273434866, -0.04941499422739454, 0.011066184126173328 },
    { 0.04266580614034393, -0.056676719885432776, -0.012211565948280823 },
    { 0.046282901877821525, -0.05122361281987856, -0.0018777366800739603 },
    { 0.023372612606002745, -0.06173002501351367, 0.009131871943873007 },
    { 0.023367843325104342, -0.06316252550455093, 0.0066765784299739755 },
    { 0.054344190387603894, -0.019733825267703814, -0.006325685136371051 }
  };
  struct{ int id[3]; double n[3]; } face[] = {
    { { 17, 14, 16 }, { -0.275538794198111, -0.8152699694966629, -0.5093262704090192 } },
    { { 18, 14, 17 }, { -0.40991332241145984, -0.7598944142675286, -0.5045111963818127 } },
    { { 18, 12, 14 }, { -0.5122485109852711, -0.6964947725186468, -0.5024902932869162 } }
  };
  zVec3D v1[40], v2[37];
  zVec3DData data;
  zPH3D ph1, ph2, ph;
  zCC3D cc;
  double vi;
  int i, j, k, l, count;
  bool result = true;

  for( i=0; i<40; i++ ) zVec3DCreate( &v1[i], p1[i][0], p1[i][1], p1[i][2] );
  for( i=0; i<37; i++ ) zVec3DCreate( &v2[i], p2[i][0], p2[i][1], p2[i][2] );
  zVec3DDataAssignArrayDirect( &data, v1, 40 );
  zVec3DDataConvexHull( &data, &ph1 );
  zVec3DDataDestroy( &data );
  zVec3DDataAssignArrayDirect( &data, v2, 37 );
  zVec3DDataConvexHull( &data, &ph2 );
  zVec3DDataDestroy( &data );
  for( i=0; i<3; i++ )
    for( j=0; j<zPH3DFaceNum(&ph1); j++ ){
      for( count=0, k=0; k<3; k++ )
        for( l=0; l<3; l++ )
          if( zVec3DEqual( zTri3DVert(zPH3DFace(&ph1,j),k), &v1[face[i].id[l]] ) ) count++;
      if( count == 3 )
        zVec3DCreate( zTri3DNorm(zPH3DFace(&ph1,j)), face[i].n[0], face[i].n[1], face[i].n[2] );
    }
  if( zIntersectPH3D( &ph1, &ph2, &ph ) ){
    vi = volume_ph( &ph );
    zPH3DDestroy( &ph );
  } else
    vi = 0;
  if( !create_cc( &cc, &ph1, &ph2 ) || !zCC3DIntersect( &cc, &ph2 ) || !check_result( &cc, vi, 1.0e-9 * vi ) ) result = false;
  zCC3DDestroy( &cc );
  zPH3DDestroy( &ph1 );
  zPH3DDestroy( &ph2 );
  zAssert( zCC3DIntersect (numerical dent made by a cut), result );
}

/* subtraction that changes the topology: a rod through a box makes a torus, and a slab across a
 * box separates it into two components. */
void assert_cc3d_topology(void)
{
  zCC3D cc;
  zPH3D box, rod, slab, ph;
  zVec3D lo, hi;
  zMat3D r;
  double w;
  bool result[2] = { true, true };
  int i;

  for( i=0; i<N/10; i++ ){
    zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
    zVec3DCreate( &lo, 0, 0, 0 );
    zVec3DCreate( &hi, 1, 1, 1 );
    create_box_ph( &box, &lo, &hi, &r, 0, 1 );
    w = zRandF(0.1,0.8);
    zVec3DCreate( &lo, 0.5-0.5*w, 0.5-0.5*w, -1 );
    zVec3DCreate( &hi, 0.5+0.5*w, 0.5+0.5*w, 2 );
    create_box_ph( &rod, &lo, &hi, &r, 0, 1 );
    zVec3DCreate( &lo, -1, -1, 0.5-0.5*w );
    zVec3DCreate( &hi, 2, 2, 0.5+0.5*w );
    create_box_ph( &slab, &lo, &hi, &r, 0, 1 );

    create_cc( &cc, &box, &rod );
    if( !zCC3DSubtract( &cc, &rod ) || !check_result( &cc, 1 - w*w, 1.0e-12 ) ) result[0] = false;
    if( zCC3DToPH3D( &cc, &ph ) ){
      if( ph_euler_characteristic( &ph ) != 0 ) result[0] = false;
      zPH3DDestroy( &ph );
    } else
      result[0] = false;
    zCC3DDestroy( &cc );

    create_cc( &cc, &box, &slab );
    if( !zCC3DSubtract( &cc, &slab ) || !check_result( &cc, 1 - w, 1.0e-12 ) ) result[1] = false;
    if( zCC3DToPH3D( &cc, &ph ) ){
      if( ph_euler_characteristic( &ph ) != 4 ) result[1] = false;
      zPH3DDestroy( &ph );
    } else
      result[1] = false;
    zCC3DDestroy( &cc );

    zPH3DDestroy( &box );
    zPH3DDestroy( &rod );
    zPH3DDestroy( &slab );
  }
  zAssert( zCC3DSubtract (box with a hole), result[0] );
  zAssert( zCC3DSubtract (box separated into two), result[1] );
}

/* merge of polyhedra out of the universe, which is enlarged. The result is compared with that in a
 * universe large enough from the beginning. */
void assert_cc3d_enlarge(void)
{
  zCC3D cc, ref;
  zPH3D ph0, ph[4], ph_out;
  zAABox3D big;
  double scale, v, vr;
  int i, j, m;
  bool result = true;

  for( i=0; i<N/2; i++ ){
    scale = pow( 10, zRandF(-4,4) );
    create_random_ph( &ph0, 0, scale );
    zAABox3DCreate( &big, -20*scale, -20*scale, -20*scale, 20*scale, 20*scale, 20*scale );
    zCC3DFromPH3D( &cc, &ph0 );
    zCC3DCreate( &ref, &big );
    zCC3DMerge( &ref, &ph0 );
    m = 1 + i % 4;
    for( j=0; j<m; j++ ){
      create_random_ph( &ph[j], zRandF(-6,6), scale );
      if( !zCC3DMerge( &cc, &ph[j] ) || !zCC3DCheck( &cc ) ) result = false;
      zCC3DMerge( &ref, &ph[j] );
    }
    if( zCC3DToPH3D( &ref, &ph_out ) ){
      vr = volume_ph( &ph_out );
      zPH3DDestroy( &ph_out );
    } else
      vr = 0;
    if( zCC3DToPH3D( &cc, &ph_out ) ){
      v = volume_ph( &ph_out );
      if( !zPH3DIsClosed( &ph_out ) ) result = false;
      zPH3DDestroy( &ph_out );
    } else
      v = 0;
    if( !zIsTol( v - vr, 1.0e-9 * scale*scale*scale ) ) result = false;
    zCC3DDestroy( &cc );
    zCC3DDestroy( &ref );
    zPH3DDestroy( &ph0 );
    for( j=0; j<m; j++ ) zPH3DDestroy( &ph[j] );
  }
  zAssert( zCC3DMerge (enlargement of the universe), result );
}

/* union of unit cubes in a 3x3x3 grid occupied according to bits of occ, which are shifted by
 * offset/4, rotated by r and scaled by scale. The result is a non-convex polyhedron in general. */
bool create_grid_ph(zPH3D *ph, int occ, int offset[], zMat3D *r, double scale)
{
  zCC3D cc;
  zPH3D cube;
  zVec3D lo, hi;
  zAABox3D box;
  int i;
  bool ret;

  zAABox3DCreate( &box, -10*scale, -10*scale, -10*scale, 10*scale, 10*scale, 10*scale );
  zCC3DCreate( &cc, &box );
  for( i=0; i<27; i++ ){
    if( !( occ & 1 << i ) ) continue;
    zVec3DCreate( &lo, i%3 + 0.25*offset[0], (i/3)%3 + 0.25*offset[1], i/9 + 0.25*offset[2] );
    zVec3DCreate( &hi, lo.c.x + 1, lo.c.y + 1, lo.c.z + 1 );
    create_box_ph( &cube, &lo, &hi, r, 0, scale );
    zCC3DMerge( &cc, &cube );
    zPH3DDestroy( &cube );
  }
  ret = zCC3DToPH3D( &cc, ph ) != NULL;
  zCC3DDestroy( &cc );
  return ret;
}

/* check if a point of a fine grid with the interval 1/4 is in the union of cubes. */
bool grid_is_inside(int occ, int offset[], int x, int y, int z)
{
  x -= offset[0]; y -= offset[1]; z -= offset[2];
  if( x < 0 || y < 0 || z < 0 || x >= 12 || y >= 12 || z >= 12 ) return false;
  return ( occ & 1 << ( x/4 + 3*( y/4 + 3*( z/4 ) ) ) ) != 0;
}

/* volumes of the intersection, the difference and the union of two unions of cubes. */
void grid_volume(int occ1, int offset1[], int occ2, int offset2[], double v[])
{
  int x, y, z;
  bool in1, in2;

  v[0] = v[1] = v[2] = 0;
  for( x=0; x<16; x++ )
    for( y=0; y<16; y++ )
      for( z=0; z<16; z++ ){
        in1 = grid_is_inside( occ1, offset1, x, y, z );
        in2 = grid_is_inside( occ2, offset2, x, y, z );
        if( in1 && in2 ) v[0] += 1.0/64;
        if( in1 && !in2 ) v[1] += 1.0/64;
        if( in1 || in2 ) v[2] += 1.0/64;
      }
}

/* conversion of non-convex polyhedra, and operations on them. Unions of cubes in a grid are compared
 * with the volumes computed on a fine grid. They include edges shared by four faces, along which two
 * cubes touch each other. */
void assert_cc3d_nonconvex(void)
{
  zCC3D cc;
  zPH3D ph1, ph2;
  zMat3D r;
  int i, k, op, occ1, occ2, offset1[3] = { 0, 0, 0 }, offset2[3];
  double scale, v[3];
  bool result[4] = { true, true, true, true };

  for( i=0; i<N/2; i++ ){
    scale = pow( 10, zRandF(-3,3) );
    zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
    occ1 = zRandI( 1, ( 1 << 27 ) - 1 );
    occ2 = zRandI( 1, ( 1 << 27 ) - 1 );
    for( k=0; k<3; k++ ) offset2[k] = i % 2 ? zRandI(0,3) : 0;
    if( !create_grid_ph( &ph1, occ1, offset1, &r, scale ) ||
        !create_grid_ph( &ph2, occ2, offset2, &r, scale ) ) continue;
    grid_volume( occ1, offset1, occ2, offset2, v );
    if( !zCC3DFromPH3D( &cc, &ph1 ) || !check_result( &cc, ( v[1] + v[0] ) * scale*scale*scale, 1.0e-9*scale*scale*scale ) ) result[0] = false;
    zCC3DDestroy( &cc );
    for( op=0; op<3; op++ ){
      if( !create_cc( &cc, &ph1, &ph2 ) ||
          !( op == 0 ? zCC3DIntersect( &cc, &ph2 ) : op == 1 ? zCC3DSubtract( &cc, &ph2 ) : zCC3DMerge( &cc, &ph2 ) ) ||
          !check_result( &cc, v[op] * scale*scale*scale, 1.0e-9*scale*scale*scale ) ) result[op+1] = false;
      zCC3DDestroy( &cc );
    }
    zPH3DDestroy( &ph1 );
    zPH3DDestroy( &ph2 );
  }
  zAssert( zCC3DFromPH3D (non-convex polyhedra), result[0] );
  zAssert( zCC3DIntersect (non-convex polyhedra), result[1] );
  zAssert( zCC3DSubtract (non-convex polyhedra), result[2] );
  zAssert( zCC3DMerge (non-convex polyhedra), result[3] );
}

/* operation of a given type on a cell complex: 0 for intersection, 1 for subtraction, 2 for merge;
 * the version is 0 for the automatic choice, 1 for the convex one, and 2 for the general one. */
zCC3D *operate(zCC3D *cc, const zPH3D *ph, int op, int version)
{
  static zCC3D *(* f[3][3])(zCC3D*,const zPH3D*) = {
    { zCC3DIntersect, zCC3DIntersectConvex, zCC3DIntersectNonconvex },
    { zCC3DSubtract, zCC3DSubtractConvex, zCC3DSubtractNonconvex },
    { zCC3DMerge, zCC3DMergeConvex, zCC3DMergeNonconvex },
  };
  return f[op][version]( cc, ph );
}

/* versions for convex and general polyhedra, which do not check the polyhedra. The convex ones are
 * tested on random convex polyhedra, and the general ones on both of them and unions of cubes. */
void assert_cc3d_versions(void)
{
  zCC3D cc;
  zPH3D ph1, ph2, ph;
  zMat3D r;
  double scale, v[3], v1, v2, vi, v3;
  int i, k, op, version, occ1, occ2, offset1[3] = { 0, 0, 0 }, offset2[3];
  bool result[2][4] = { { true, true, true, true }, { true, true, true, true } };

  for( i=0; i<N/2; i++ ){
    scale = pow( 10, zRandF(-4,4) );
    create_random_ph( &ph1, 0, scale );
    create_random_ph( &ph2, zRandF(0,0.8), scale );
    v1 = volume_ph( &ph1 );
    v2 = volume_ph( &ph2 );
    if( zIntersectPH3D( &ph1, &ph2, &ph ) ){
      vi = volume_ph( &ph );
      zPH3DDestroy( &ph );
    } else
      vi = 0;
    v3 = scale * scale * scale;
    v[0] = vi; v[1] = v1 - vi; v[2] = v1 + v2 - vi;
    for( version=1; version<=2; version++ ){
      if( !( version == 1 ? zCC3DFromPH3DConvex( &cc, &ph1 ) : zCC3DFromPH3DNonconvex( &cc, &ph1 ) ) ||
          !check_result( &cc, v1, 1.0e-6 * v3 ) ) result[version-1][0] = false;
      zCC3DDestroy( &cc );
      for( op=0; op<3; op++ ){
        if( !create_cc( &cc, &ph1, &ph2 ) || !operate( &cc, &ph2, op, version ) ||
            !check_result( &cc, v[op], 1.0e-6 * v3 ) ) result[version-1][op+1] = false;
        zCC3DDestroy( &cc );
      }
    }
    zPH3DDestroy( &ph1 );
    zPH3DDestroy( &ph2 );
  }
  for( i=0; i<N/2; i++ ){
    scale = pow( 10, zRandF(-3,3) );
    zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
    occ1 = zRandI( 1, ( 1 << 27 ) - 1 );
    occ2 = zRandI( 1, ( 1 << 27 ) - 1 );
    for( k=0; k<3; k++ ) offset2[k] = zRandI(0,3);
    if( !create_grid_ph( &ph1, occ1, offset1, &r, scale ) ||
        !create_grid_ph( &ph2, occ2, offset2, &r, scale ) ) continue;
    grid_volume( occ1, offset1, occ2, offset2, v );
    v3 = scale * scale * scale;
    if( !zCC3DFromPH3DNonconvex( &cc, &ph1 ) || !check_result( &cc, ( v[1] + v[0] ) * v3, 1.0e-9 * v3 ) ) result[1][0] = false;
    zCC3DDestroy( &cc );
    for( op=0; op<3; op++ ){
      if( !create_cc( &cc, &ph1, &ph2 ) || !operate( &cc, &ph2, op, 2 ) ||
          !check_result( &cc, v[op] * v3, 1.0e-9 * v3 ) ) result[1][op+1] = false;
      zCC3DDestroy( &cc );
    }
    zPH3DDestroy( &ph1 );
    zPH3DDestroy( &ph2 );
  }
  zAssert( zCC3DFromPH3DConvex, result[0][0] );
  zAssert( zCC3DIntersectConvex, result[0][1] );
  zAssert( zCC3DSubtractConvex, result[0][2] );
  zAssert( zCC3DMergeConvex, result[0][3] );
  zAssert( zCC3DFromPH3DNonconvex, result[1][0] );
  zAssert( zCC3DIntersectNonconvex, result[1][1] );
  zAssert( zCC3DSubtractNonconvex, result[1][2] );
  zAssert( zCC3DMergeNonconvex, result[1][3] );
}

/* intersection of two polyhedra starting from the intersection of their bounding boxes, which is
 * the way to compute the interference of two solids. The latter cases have no face of the second
 * polyhedron in the region where the first one is. */
void assert_cc3d_from_aabox(void)
{
  zCC3D cc;
  zPH3D ph1, ph2;
  zAABox3D box;
  zVec3D lo, hi;
  zMat3D r;
  double scale, v[3], d, v3;
  int i, k, occ1, occ2, offset1[3] = { 0, 0, 0 }, offset2[3];
  bool result[4] = { true, true, true, true };

  for( i=0; i<N/2; i++ ){
    zAABox3DCreate( &box, zRandF(-2,-1), zRandF(-2,-1), zRandF(-2,-1), zRandF(1,2), zRandF(1,2), zRandF(1,2) );
    if( !zCC3DFromAABox3D( &cc, &box ) ||
        !check_result( &cc, zAABox3DVolume(&box), zTOL ) ) result[0] = false;
    zCC3DDestroy( &cc );
  }
  for( i=0; i<N/2; i++ ){
    scale = pow( 10, zRandF(-3,3) );
    zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
    occ1 = zRandI( 1, ( 1 << 27 ) - 1 );
    occ2 = zRandI( 1, ( 1 << 27 ) - 1 );
    for( k=0; k<3; k++ ) offset2[k] = zRandI(0,3);
    if( !create_grid_ph( &ph1, occ1, offset1, &r, scale ) ||
        !create_grid_ph( &ph2, occ2, offset2, &r, scale ) ) continue;
    grid_volume( occ1, offset1, occ2, offset2, v );
    v3 = scale * scale * scale;
    if( zIntersectPH3DBox( &ph1, &ph2, &box ) ){
      d = zMax3( box.max.c.x - box.min.c.x, box.max.c.y - box.min.c.y, box.max.c.z - box.min.c.z );
      for( k=0; k<3; k++ ){
        box.min.e[k] -= 1.0e-3 * d;
        box.max.e[k] += 1.0e-3 * d;
      }
      if( !zCC3DFromAABox3D( &cc, &box ) || !zCC3DIntersectNonconvex( &cc, &ph1 ) || !zCC3DIntersectNonconvex( &cc, &ph2 ) ||
          !check_result( &cc, v[0] * v3, 1.0e-9 * v3 ) ) result[1] = false;
      zCC3DDestroy( &cc );
    } else
      if( !zIsTol( v[0], 1.0e-9 ) ) result[1] = false;
    zPH3DDestroy( &ph1 );
    zPH3DDestroy( &ph2 );
  }
  /* an L-shaped solid of three cubes, and a small cube in its notch or in it */
  zMat3DIdent( &r );
  if( !create_grid_ph( &ph2, 1 | 1<<1 | 1<<3, offset1, &r, 1 ) ){
    result[2] = result[3] = false;
  } else{
    for( i=0; i<2; i++ ){
      zVec3DCreate( &lo, 1.4, 1.4, 0.4 ); /* in the notch */
      if( i == 1 ) zVec3DCreate( &lo, 0.4, 0.4, 0.4 ); /* in the solid */
      zVec3DCreate( &hi, lo.c.x + 0.2, lo.c.y + 0.2, lo.c.z + 0.2 );
      create_box_ph( &ph1, &lo, &hi, &r, 0, 1 );
      if( !zCC3DFromPH3D( &cc, &ph1 ) || !zCC3DIntersectNonconvex( &cc, &ph2 ) ||
          !check_result( &cc, i == 0 ? 0 : 0.008, 1.0e-12 ) ) result[2+i] = false;
      zCC3DDestroy( &cc );
      zPH3DDestroy( &ph1 );
    }
    zPH3DDestroy( &ph2 );
  }
  zAssert( zCC3DFromAABox3D, result[0] );
  zAssert( zCC3DFromAABox3D + zCC3DIntersectNonconvex (non-convex polyhedra), result[1] );
  zAssert( zCC3DIntersectNonconvex (region outside without face), result[2] );
  zAssert( zCC3DIntersectNonconvex (region inside without face), result[3] );
}

/* a polyhedron that consists of two polyhedra. */
bool concat_ph(zPH3D *ph1, zPH3D *ph2, zPH3D *ph)
{
  int i;

  if( !zPH3DAlloc( ph, zPH3DVertNum(ph1)+zPH3DVertNum(ph2), zPH3DFaceNum(ph1)+zPH3DFaceNum(ph2) ) ) return false;
  for( i=0; i<zPH3DVertNum(ph1); i++ ) zVec3DCopy( zPH3DVert(ph1,i), zPH3DVert(ph,i) );
  for( i=0; i<zPH3DVertNum(ph2); i++ ) zVec3DCopy( zPH3DVert(ph2,i), zPH3DVert(ph,zPH3DVertNum(ph1)+i) );
  for( i=0; i<zPH3DFaceNum(ph1); i++ )
    zTri3DCreate( zPH3DFace(ph,i),
      zPH3DVert(ph,zPH3DFaceVert(ph1,i,0)-zPH3DVertBuf(ph1)),
      zPH3DVert(ph,zPH3DFaceVert(ph1,i,1)-zPH3DVertBuf(ph1)),
      zPH3DVert(ph,zPH3DFaceVert(ph1,i,2)-zPH3DVertBuf(ph1)) );
  for( i=0; i<zPH3DFaceNum(ph2); i++ )
    zTri3DCreate( zPH3DFace(ph,zPH3DFaceNum(ph1)+i),
      zPH3DVert(ph,zPH3DVertNum(ph1)+(zPH3DFaceVert(ph2,i,0)-zPH3DVertBuf(ph2))),
      zPH3DVert(ph,zPH3DVertNum(ph1)+(zPH3DFaceVert(ph2,i,1)-zPH3DVertBuf(ph2))),
      zPH3DVert(ph,zPH3DVertNum(ph1)+(zPH3DFaceVert(ph2,i,2)-zPH3DVertBuf(ph2))) );
  return true;
}

/* a polyhedron that consists of two convex components, each of which is locally convex at every
 * edge but which is not convex as a whole. */
void assert_cc3d_two_components(void)
{
  zCC3D cc;
  zPH3D b1, b2, two, big;
  zVec3D lo, hi;
  zMat3D r;
  double scale, d;
  int i;
  bool result[3] = { true, true, true };

  for( i=0; i<N/2; i++ ){
    scale = pow( 10, zRandF(-3,3) );
    d = zRandF( 1.5, 3 ); /* distance between the two unit cubes */
    zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
    zVec3DCreate( &lo, 0, 0, 0 ); zVec3DCreate( &hi, 1, 1, 1 );
    create_box_ph( &b1, &lo, &hi, &r, 0, scale );
    zVec3DCreate( &lo, d, 0, 0 ); zVec3DCreate( &hi, d+1, 1, 1 );
    create_box_ph( &b2, &lo, &hi, &r, 0, scale );
    zVec3DCreate( &lo, -1, -1, -1 ); zVec3DCreate( &hi, d+2, 2, 2 );
    create_box_ph( &big, &lo, &hi, &r, 0, scale );
    if( !concat_ph( &b1, &b2, &two ) ){
      result[0] = result[1] = result[2] = false;
      break;
    }
    if( !zCC3DFromPH3D( &cc, &two ) || !check_result( &cc, 2*scale*scale*scale, 1.0e-9*scale*scale*scale ) ) result[0] = false;
    zCC3DDestroy( &cc );
    if( !zCC3DFromPH3D( &cc, &big ) || !zCC3DIntersect( &cc, &two ) ||
        !check_result( &cc, 2*scale*scale*scale, 1.0e-9*scale*scale*scale ) ) result[1] = false;
    zCC3DDestroy( &cc );
    if( !zCC3DFromPH3D( &cc, &big ) || !zCC3DSubtract( &cc, &two ) ||
        !check_result( &cc, ( 9*(d+3) - 2 )*scale*scale*scale, 1.0e-9*scale*scale*scale ) ) result[2] = false;
    zCC3DDestroy( &cc );
    zPH3DDestroy( &b1 );
    zPH3DDestroy( &b2 );
    zPH3DDestroy( &big );
    zPH3DDestroy( &two );
  }
  zAssert( zCC3DFromPH3D (polyhedron of two components), result[0] );
  zAssert( zCC3DIntersect (polyhedron of two components), result[1] );
  zAssert( zCC3DSubtract (polyhedron of two components), result[2] );
}

/* polyhedra not to be accepted: an open one and one with faces oriented inward. */
void assert_cc3d_invalid(void)
{
  zCC3D cc;
  zPH3D ph;
  zVec3D lo, hi;
  zMat3D r;
  bool result;

  zVec3DCreate( &lo, 0, 0, 0 );
  zVec3DCreate( &hi, 1, 1, 1 );
  zMat3DIdent( &r );
  create_box_ph( &ph, &lo, &hi, &r, 0, 1 );
  zPH3DFlipDRC( &ph );
  result = !zCC3DFromPH3D( &cc, &ph );
  zPH3DFlipDRC( &ph );
  zPH3DSetFaceNum( &ph, zPH3DFaceNum(&ph) - 1 );
  result = result && !zCC3DFromPH3D( &cc, &ph );
  zPH3DSetFaceNum( &ph, zPH3DFaceNum(&ph) + 1 );
  zPH3DDestroy( &ph );
  zAssert( zCC3DFromPH3D (invalid polyhedra), result );
}

/* area of a polyhedron. */
double area_ph(zPH3D *ph)
{
  double area = 0;
  int i;

  for( i=0; i<zPH3DFaceNum(ph); i++ ) area += zTri3DArea( zPH3DFace(ph,i) );
  return area;
}

/* cut of a given version: 0 for the automatic choice, 1 for the convex one, and 2 for the general one. */
zPH3D *cut_version(zCC3D *cc, const zPH3D *ph, int version, zPH3D *cut)
{
  static zPH3D *(* f[3])(zCC3D*,const zPH3D*,zPH3D*) = { zCC3DCut, zCC3DCutConvex, zCC3DCutNonconvex };
  return f[version]( cc, ph, cut );
}

/* cut of the surface of a unit cube by a box which removes a half of it, a rod through it, a box
 * apart from it and a box including it. */
void assert_cc3d_cut_by_ph3d(void)
{
  zCC3D cc;
  zPH3D cube, box, cut;
  zVec3D lo, hi;
  zMat3D r;
  double w;
  bool result[4] = { true, true, true, true };
  int i, version;

  for( i=0; i<N/10; i++ ) for( version=0; version<3; version++ ){
    zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
    zVec3DCreate( &lo, 0, 0, 0 );
    zVec3DCreate( &hi, 1, 1, 1 );
    create_box_ph( &cube, &lo, &hi, &r, 0, 1 );
    w = zRandF(0.1,0.9);
    /* a half */
    zVec3DCreate( &lo, w, -1, -1 );
    zVec3DCreate( &hi, 2, 2, 2 );
    create_box_ph( &box, &lo, &hi, &r, 0, 1 );
    zCC3DFromPH3D( &cc, &cube );
    if( !cut_version( &cc, &box, version, &cut ) ) result[0] = false;
    else{
      if( zPH3DIsClosed( &cut ) || !zIsTol( area_ph( &cut ) - ( 1 + 4*w ), 1.0e-10 ) ) result[0] = false;
      zPH3DDestroy( &cut );
    }
    if( !check_result( &cc, w, 1.0e-12 ) ) result[0] = false;
    zCC3DDestroy( &cc );
    zPH3DDestroy( &box );
    /* a rod */
    zVec3DCreate( &lo, 0.5-0.5*w, 0.5-0.5*w, -1 );
    zVec3DCreate( &hi, 0.5+0.5*w, 0.5+0.5*w, 2 );
    create_box_ph( &box, &lo, &hi, &r, 0, 1 );
    zCC3DFromPH3D( &cc, &cube );
    if( !cut_version( &cc, &box, version, &cut ) ) result[1] = false;
    else{
      if( zPH3DIsClosed( &cut ) || !zIsTol( area_ph( &cut ) - ( 6 - 2*w*w ), 1.0e-10 ) ) result[1] = false;
      zPH3DDestroy( &cut );
    }
    zCC3DDestroy( &cc );
    zPH3DDestroy( &box );
    /* a box apart from the cube */
    zVec3DCreate( &lo, 2, 2, 2 );
    zVec3DCreate( &hi, 3, 3, 3 );
    create_box_ph( &box, &lo, &hi, &r, 0, 1 );
    zCC3DFromPH3D( &cc, &cube );
    if( !cut_version( &cc, &box, version, &cut ) ) result[2] = false;
    else{
      if( !zPH3DIsClosed( &cut ) || !zIsTol( area_ph( &cut ) - 6, 1.0e-10 ) ) result[2] = false;
      zPH3DDestroy( &cut );
    }
    zCC3DDestroy( &cc );
    zPH3DDestroy( &box );
    /* a box including the cube */
    zVec3DCreate( &lo, -1, -1, -1 );
    zVec3DCreate( &hi, 2, 2, 2 );
    create_box_ph( &box, &lo, &hi, &r, 0, 1 );
    zCC3DFromPH3D( &cc, &cube );
    if( cut_version( &cc, &box, version, &cut ) ) result[3] = false;
    zCC3DDestroy( &cc );
    zPH3DDestroy( &box );
    zPH3DDestroy( &cube );
  }
  zAssert( zCC3DCut + zCC3DCutConvex + zCC3DCutNonconvex (half of a cube), result[0] );
  zAssert( zCC3DCut + zCC3DCutConvex + zCC3DCutNonconvex (rod through a cube), result[1] );
  zAssert( zCC3DCut + zCC3DCutConvex + zCC3DCutNonconvex (box apart from a cube), result[2] );
  zAssert( zCC3DCut + zCC3DCutConvex + zCC3DCutNonconvex (box including a cube), result[3] );
}

/* sum of the area normal vectors of the faces of a polyhedron. */
zVec3D *area_normal_ph(zPH3D *ph, zVec3D *norm)
{
  int i;

  zVec3DZero( norm );
  for( i=0; i<zPH3DFaceNum(ph); i++ )
    zVec3DCatDRC( norm, zTri3DArea( zPH3DFace(ph,i) ), zTri3DNorm( zPH3DFace(ph,i) ) );
  return norm;
}

/* volume, barycenter and area normal vector of a half of a unit cube cut by a box, and those of an
 * empty solid and a solid without faces made by the last operation. */
void assert_cc3d_mass_property_cube(void)
{
  zCC3D cc;
  zPH3D cube, box;
  zVec3D lo, hi, c, norm, c_expected, norm_expected;
  zMat3D r;
  double w;
  bool result[3] = { true, true, true };
  int i;

  for( i=0; i<N; i++ ){
    zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
    zVec3DCreate( &lo, 0, 0, 0 );
    zVec3DCreate( &hi, 1, 1, 1 );
    create_box_ph( &cube, &lo, &hi, &r, 0, 1 );
    w = zRandF(0.1,0.9);
    /* a half */
    zVec3DCreate( &lo, w, -1, -1 );
    zVec3DCreate( &hi, 2, 2, 2 );
    create_box_ph( &box, &lo, &hi, &r, 0, 1 );
    zVec3DCreate( &c, 0.5*(1+w), 0.5, 0.5 );
    zMulMat3DVec3D( &r, &c, &c_expected );
    zVec3DCreate( &norm, -1, 0, 0 );
    zMulMat3DVec3D( &r, &norm, &norm_expected );
    if( !zCC3DFromPH3D( &cc, &cube ) || !zCC3DIntersect( &cc, &box ) ||
        !zIsTol( zCC3DVolume( &cc ) - ( 1 - w ), 1.0e-12 ) ||
        !zCC3DBarycenter( &cc, &c ) || !zVec3DEqual( &c, &c_expected ) ||
        !zCC3DAreaNormalVec( &cc, &norm ) || !zVec3DEqual( &norm, &norm_expected ) ) result[0] = false;
    zCC3DDestroy( &cc );
    zPH3DDestroy( &box );
    /* a box apart from the cube */
    zVec3DCreate( &lo, 2, 2, 2 );
    zVec3DCreate( &hi, 3, 3, 3 );
    create_box_ph( &box, &lo, &hi, &r, 0, 1 );
    if( !zCC3DFromPH3D( &cc, &cube ) || !zCC3DIntersect( &cc, &box ) ||
        zCC3DVolume( &cc ) != 0 ||
        zCC3DBarycenter( &cc, &c ) || !zVec3DIsTiny( &c ) ||
        zCC3DAreaNormalVec( &cc, &norm ) || !zVec3DIsTiny( &norm ) ) result[1] = false;
    zCC3DDestroy( &cc );
    zPH3DDestroy( &box );
    /* a box including the cube */
    zVec3DCreate( &lo, -1, -1, -1 );
    zVec3DCreate( &hi, 2, 2, 2 );
    create_box_ph( &box, &lo, &hi, &r, 0, 1 );
    zVec3DCreate( &c, 0.5, 0.5, 0.5 );
    zMulMat3DVec3D( &r, &c, &c_expected );
    if( !zCC3DFromPH3D( &cc, &cube ) || !zCC3DIntersect( &cc, &box ) ||
        !zIsTol( zCC3DVolume( &cc ) - 1, 1.0e-12 ) ||
        !zCC3DBarycenter( &cc, &c ) || !zVec3DEqual( &c, &c_expected ) ||
        zCC3DAreaNormalVec( &cc, &norm ) || !zVec3DIsTiny( &norm ) ) result[2] = false;
    zCC3DDestroy( &cc );
    zPH3DDestroy( &box );
    zPH3DDestroy( &cube );
  }
  zAssert( zCC3DVolume + zCC3DBarycenter + zCC3DAreaNormalVec (half of a cube), result[0] );
  zAssert( zCC3DVolume + zCC3DBarycenter + zCC3DAreaNormalVec (empty solid), result[1] );
  zAssert( zCC3DAreaNormalVec (no face made by the last operation), result[2] );
}

/* volume and barycenter compared with those of the converted polyhedron, and area normal vectors
 * after the intersection and the subtraction, which are opposite to each other, and the latter of
 * which is opposite to that of the rest of the original surface. */
bool check_mass_property(zPH3D *ph1, zPH3D *ph2, bool convex, double scale)
{
  zCC3D cc;
  zPH3D ph;
  zVec3D c, c_expected, ni, ns, nc;
  double s2, s3;
  bool ret = true;

  s2 = scale * scale;
  s3 = s2 * scale;
  if( !( convex ? zCC3DFromPH3DConvex( &cc, ph1 ) : zCC3DFromPH3DNonconvex( &cc, ph1 ) ) ) return false;
  if( !( convex ? zCC3DIntersectConvex( &cc, ph2 ) : zCC3DIntersectNonconvex( &cc, ph2 ) ) ){
    ret = false;
    goto TERMINATE;
  }
  if( !zCC3DToPH3D( &cc, &ph ) ){ /* empty */
    if( zCC3DVolume( &cc ) != 0 || zCC3DBarycenter( &cc, &c ) ) ret = false;
    goto TERMINATE;
  }
  zPH3DBarycenter( &ph, &c_expected );
  if( !zIsTol( zCC3DVolume( &cc ) - zPH3DVolume( &ph ), 1.0e-9 * s3 ) ||
      !zCC3DBarycenter( &cc, &c ) || !zVec3DIsTol( zVec3DSubDRC( &c, &c_expected ), 1.0e-9 * scale ) ) ret = false;
  zPH3DDestroy( &ph );
  if( !zCC3DAreaNormalVec( &cc, &ni ) ) zVec3DZero( &ni );
  zCC3DDestroy( &cc );

  if( !( convex ? zCC3DFromPH3DConvex( &cc, ph1 ) : zCC3DFromPH3DNonconvex( &cc, ph1 ) ) ) return false;
  if( !( convex ? zCC3DCutConvex( &cc, ph2, &ph ) : zCC3DCutNonconvex( &cc, ph2, &ph ) ) ){
    ret = false;
    goto TERMINATE;
  }
  area_normal_ph( &ph, &nc );
  zPH3DDestroy( &ph );
  if( !zCC3DAreaNormalVec( &cc, &ns ) ) zVec3DZero( &ns );
  zVec3DAddDRC( &ni, &ns );
  zVec3DAddDRC( &ns, &nc );
  if( !zVec3DIsTol( &ni, 1.0e-9 * s2 ) || !zVec3DIsTol( &ns, 1.0e-9 * s2 ) ) ret = false;
 TERMINATE:
  zCC3DDestroy( &cc );
  return ret;
}

void assert_cc3d_mass_property(void)
{
  zPH3D ph1, ph2;
  zMat3D r;
  double scale;
  int i, k, occ1, occ2, offset1[3] = { 0, 0, 0 }, offset2[3];
  bool result[2] = { true, true };

  for( i=0; i<N/2; i++ ){
    scale = pow( 10, zRandF(-3,3) );
    create_random_ph( &ph1, 0, scale );
    create_random_ph( &ph2, zRandF(0,0.8), scale );
    if( !check_mass_property( &ph1, &ph2, true, scale ) ) result[0] = false;
    zPH3DDestroy( &ph1 );
    zPH3DDestroy( &ph2 );
  }
  for( i=0; i<N/2; i++ ){
    scale = pow( 10, zRandF(-3,3) );
    zMat3DFromZYX( &r, zRandF(-zPI,zPI), zRandF(-zPI,zPI), zRandF(-zPI,zPI) );
    occ1 = zRandI( 1, ( 1 << 27 ) - 1 );
    occ2 = zRandI( 1, ( 1 << 27 ) - 1 );
    for( k=0; k<3; k++ ) offset2[k] = zRandI(0,3);
    if( !create_grid_ph( &ph1, occ1, offset1, &r, scale ) ||
        !create_grid_ph( &ph2, occ2, offset2, &r, scale ) ) continue;
    if( !check_mass_property( &ph1, &ph2, false, scale ) ) result[1] = false;
    zPH3DDestroy( &ph1 );
    zPH3DDestroy( &ph2 );
  }
  zAssert( zCC3DVolume + zCC3DBarycenter + zCC3DAreaNormalVec (convex polyhedra), result[0] );
  zAssert( zCC3DVolume + zCC3DBarycenter + zCC3DAreaNormalVec (non-convex polyhedra), result[1] );
}

int main(void)
{
  zRandInit();
  assert_cc3d_create();
  assert_cc3d_cut();
  assert_cc3d_box();
  assert_cc3d_random();
  assert_cc3d_intersect_dent();
  assert_cc3d_topology();
  assert_cc3d_enlarge();
  assert_cc3d_nonconvex();
  assert_cc3d_two_components();
  assert_cc3d_versions();
  assert_cc3d_from_aabox();
  assert_cc3d_invalid();
  assert_cc3d_cut_by_ph3d();
  assert_cc3d_mass_property_cube();
  assert_cc3d_mass_property();
  return 0;
}
