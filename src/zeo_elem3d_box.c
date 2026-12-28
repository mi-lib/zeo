/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_elem3d_aabox - 3D axis-aligned box.
 */

#include <zeo/zeo_elem3d.h>

/* ********************************************************** */
/* 3D axis-aligned box class.
 *//* ******************************************************* */

/* initialize a 3D axis-aligned box. */
zAABox3D *zAABox3DInit(zAABox3D *box)
{
  zVec3DZero( &box->min );
  zVec3DZero( &box->max );
  return box;
}

/* create a 3D axis-aligned box. */
zAABox3D *zAABox3DCreate(zAABox3D *box, double x1, double y1, double z1, double x2, double y2, double z2)
{
  zVec3DCreate( &box->min, _zMin(x1,x2), _zMin(y1,y2), _zMin(z1,z2) );
  zVec3DCreate( &box->max, _zMax(x1,x2), _zMax(y1,y2), _zMax(z1,z2) );
  return box;
}

/* create a 3D axis-aligned box from its center, depth, width, and height. */
zAABox3D *zAABox3DCreateFromSize(zAABox3D *box, const zVec3D *center, double depth, double width, double height)
{
  zAABox3DXMin(box) = center->c.x - 0.5 * fabs(depth);
  zAABox3DYMin(box) = center->c.y - 0.5 * fabs(width);
  zAABox3DZMin(box) = center->c.z - 0.5 * fabs(height);
  zAABox3DXMax(box) = center->c.x + 0.5 * fabs(depth);
  zAABox3DYMax(box) = center->c.y + 0.5 * fabs(width);
  zAABox3DZMax(box) = center->c.z + 0.5 * fabs(height);
  return box;
}

/* check if two 3D axis-aligned boxes are equal. */
bool zAABox3DEqual(const zAABox3D *box1, const zAABox3D *box2)
{
  return _zVec3DEqual( &box1->min, &box2->min ) && _zVec3DEqual( &box1->max, &box2->max );
}

/* copy a 3D axis-aligned box to another. */
zAABox3D *zAABox3DCopy(const zAABox3D *src, zAABox3D *dest)
{
  zVec3DCopy( &src->min, &dest->min );
  zVec3DCopy( &src->max, &dest->max );
  return dest;
}

/* merge two axis-aligned boxes. */
zAABox3D *zAABox3DMerge(zAABox3D *dest, const zAABox3D *src1, const zAABox3D *src2)
{
  return zAABox3DCreate( dest,
    _zMin( src1->min.e[zX], src2->min.e[zX] ),
    _zMin( src1->min.e[zY], src2->min.e[zY] ),
    _zMin( src1->min.e[zZ], src2->min.e[zZ] ),
    _zMax( src1->max.e[zX], src2->max.e[zX] ),
    _zMax( src1->max.e[zY], src2->max.e[zY] ),
    _zMax( src1->max.e[zZ], src2->max.e[zZ] ) );
}

/* expand a 3D axis-aligned box. */
zAABox3D *zAABox3DExpand(const zAABox3D *src, double magnitude, zAABox3D *dest)
{
  zVec3D center;

  if( magnitude < 0 ){
    ZRUNWARN( ZEO_WARN_AABOX3D_NEGATIVE_MAGNITUDE );
    magnitude *= -1;
  }
  zAABox3DCenter( src, &center );
  return zAABox3DCreateFromSize( dest, &center,
    zAABox3DDepth(src) * magnitude, zAABox3DWidth(src) * magnitude, zAABox3DHeight(src) * magnitude );
}

/* the closest point from a 3D point to a 3D axis-aligned box. */
double zAABox3DClosest(const zAABox3D *box, const zVec3D *point, zVec3D *closestpoint)
{
  zVec3DCreate( closestpoint,
    zLimit( point->c.x, zAABox3DXMin(box), zAABox3DXMax(box) ),
    zLimit( point->c.y, zAABox3DYMin(box), zAABox3DYMax(box) ),
    zLimit( point->c.z, zAABox3DZMin(box), zAABox3DZMax(box) ) );
  return zVec3DDist( point, closestpoint );
}

/* distance from a point to a 3D axis-aligned box. */
double zAABox3DSqrDistFromPoint(const zAABox3D *box, const zVec3D *point)
{
  int i;
  double d2 = 0;

  for( i=zX; i<=zZ; i++ ){
    if( point->e[i] < box->min.e[i] )
      d2 += zSqr( point->e[i] - box->min.e[i] );
    else
    if( point->e[i] > box->max.e[i] )
      d2 += zSqr( point->e[i] - box->max.e[i] );
  }
  return d2;
}

/* the signed distance of a point from a box, where e is the excesses of the coordinates of the point
 * over the box along the three axes. It is the maximum of the excesses if all of them are
 * non-positive, and the norm of the positive excesses otherwise. */
static double _zBox3DExcessSignedDist(const double e[])
{
  double emax = -HUGE_VAL, d2 = 0;
  int i;

  for( i=0; i<3; i++ ){
    if( e[i] > emax ) emax = e[i];
    if( e[i] > 0 ) d2 += e[i] * e[i];
  }
  return emax <= 0 ? emax : sqrt( d2 );
}

/* the excesses of the coordinates of a point over a 3D axis-aligned box. */
static void _zAABox3DExcess(const zAABox3D *box, const zVec3D *point, double e[])
{
  int i;

  for( i=0; i<3; i++ )
    e[i] = _zMax( box->min.e[i] - point->e[i], point->e[i] - box->max.e[i] );
}

/* signed distance from a point to a 3D axis-aligned box. */
double zAABox3DSignedDistFromPoint(const zAABox3D *box, const zVec3D *point)
{
  double e[3];

  _zAABox3DExcess( box, point, e );
  return _zBox3DExcessSignedDist( e );
}

/* check if the signed distance of a point from a box is less than a margin, where e is the excesses
 * of the coordinates of the point over the box along the three axes. The signed distance is the
 * maximum of the excesses if all of them are non-positive, and the norm of the positive excesses
 * otherwise. */
static bool _zBox3DExcessIsInside(const double e[], double margin)
{
  double emax = -HUGE_VAL, d2 = 0;
  int i;

  for( i=0; i<3; i++ ){
    if( e[i] >= margin ) return false;
    if( e[i] > emax ) emax = e[i];
    if( e[i] > 0 ) d2 += e[i] * e[i];
  }
  return emax <= 0 ? emax < margin : d2 < margin * margin;
}

/* check if a point is inside of a 3D axis-aligned box. */
bool zAABox3DPointIsInside(const zAABox3D *box, const zVec3D *point, double margin)
{
  double e[3];

  _zAABox3DExcess( box, point, e );
  return _zBox3DExcessIsInside( e, margin );
}

/* compute volume of a 3D axis-aligned box. */
double zAABox3DVolume(const zAABox3D *box)
{
  return fabs( ( box->max.e[zX] - box->min.e[zX] )
             * ( box->max.e[zY] - box->min.e[zY] )
             * ( box->max.e[zZ] - box->min.e[zZ] ) );
}

/* get a vertex of a 3D axis-aligned box. */
zVec3D *zAABox3DVert(const zAABox3D *box, int i, zVec3D *v)
{
  _zVec3DCreate( v,
    ( (i&0x1)^(i>>1&0x1) ) ? zAABox3DXMin(box) : zAABox3DXMax(box),
    (  i&0x2             ) ? zAABox3DYMin(box) : zAABox3DYMax(box),
    (  i&0x4             ) ? zAABox3DZMin(box) : zAABox3DZMax(box) );
  return v;
}

/* enlarge a 3D axis-aligned box. */
zAABox3D *zAABox3DEnlarge(zAABox3D *aabox, const zVec3D *v)
{
  if( zAABox3DXMin(aabox) > v->c.x ) zAABox3DXMin(aabox) = v->c.x;
  if( zAABox3DXMax(aabox) < v->c.x ) zAABox3DXMax(aabox) = v->c.x;
  if( zAABox3DYMin(aabox) > v->c.y ) zAABox3DYMin(aabox) = v->c.y;
  if( zAABox3DYMax(aabox) < v->c.y ) zAABox3DYMax(aabox) = v->c.y;
  if( zAABox3DZMin(aabox) > v->c.z ) zAABox3DZMin(aabox) = v->c.z;
  if( zAABox3DZMax(aabox) < v->c.z ) zAABox3DZMax(aabox) = v->c.z;
  return aabox;
}

/* range of signed distance of a 3D axis-aligned box from a 3D plane. */
void zAABox3DDistRangeFromPlane(const zAABox3D *box, const zPlane3D *plane, double *dmin, double *dmax)
{
  zVec3D c;
  double r;

  zAABox3DCenter( box, &c );
  zVec3DSubDRC( &c, zPlane3DOrg(plane) );
  /* half the length of the projection of the box onto the normal vector */
  r = 0.5 * ( fabs( zPlane3DNorm(plane)->c.x ) * zAABox3DDepth(box)
            + fabs( zPlane3DNorm(plane)->c.y ) * zAABox3DWidth(box)
            + fabs( zPlane3DNorm(plane)->c.z ) * zAABox3DHeight(box) );
  *dmax = zVec3DInnerProd( &c, zPlane3DNorm(plane) ) + r;
  *dmin = *dmax - 2 * r;
}

/* planes of the six faces of a 3D axis-aligned box. */
zPlane3D *zAABox3DFaceToPlane3D6(const zAABox3D *box, zPlane3D plane[6])
{
  zVec3D norm;
  int k;

  for( k=0; k<3; k++ ){
    zVec3DZero( &norm );
    norm.e[k] = -1;
    zPlane3DCreate( &plane[2*k], &box->min, &norm );
    norm.e[k] = 1;
    zPlane3DCreate( &plane[2*k+1], &box->max, &norm );
  }
  return plane;
}

/* print out a 3D axis-aligned box to a file. */
void zAABox3DFPrint(FILE *fp, const zAABox3D *box)
{
  fprintf( fp, "min: " ); zVec3DFPrint( fp, &box->min );
  fprintf( fp, "max: " ); zVec3DFPrint( fp, &box->max );
}

/* print out a 3D axis-aligned box to a file in a gnuplot-friendly format. */
void zAABox3DValueFPrint(FILE *fp, const zAABox3D *box)
{
  double x0, y0, z0, x1, y1, z1;

  x0 = box->min.e[zX];
  y0 = box->min.e[zY];
  z0 = box->min.e[zZ];
  x1 = box->max.e[zX];
  y1 = box->max.e[zY];
  z1 = box->max.e[zZ];
  fprintf( fp, "%g %g %g\n", x0, y0, z0 );
  fprintf( fp, "%g %g %g\n", x1, y0, z0 );
  fprintf( fp, "%g %g %g\n", x1, y1, z0 );
  fprintf( fp, "%g %g %g\n", x0, y1, z0 );
  fprintf( fp, "%g %g %g\n", x0, y0, z0 );
  fprintf( fp, "%g %g %g\n", x0, y0, z1 );
  fprintf( fp, "%g %g %g\n", x1, y0, z1 );
  fprintf( fp, "%g %g %g\n", x1, y1, z1 );
  fprintf( fp, "%g %g %g\n", x0, y1, z1 );
  fprintf( fp, "%g %g %g\n", x0, y0, z1 );
  fprintf( fp, "\n" );
  fprintf( fp, "%g %g %g\n", x1, y0, z0 );
  fprintf( fp, "%g %g %g\n", x1, y0, z1 );
  fprintf( fp, "\n" );
  fprintf( fp, "%g %g %g\n", x1, y1, z0 );
  fprintf( fp, "%g %g %g\n", x1, y1, z1 );
  fprintf( fp, "\n" );
  fprintf( fp, "%g %g %g\n", x0, y1, z0 );
  fprintf( fp, "%g %g %g\n", x0, y1, z1 );
  fprintf( fp, "\n\n" );
}

/* ********************************************************** */
/* list of 3D axis-aligned boxes.
 *//* ******************************************************* */

/* add a 3D axis-aligned box to a list. */
zAABox3DListCell *zAABox3DListAdd(zAABox3DList *list, const zAABox3D *box)
{
  zAABox3DListCell *cell;

  if( !( cell = zAlloc( zAABox3DListCell, 1 ) ) ){
    ZALLOCERROR();
    return NULL;
  }
  zAABox3DCopy( box, &cell->data );
  zListInsertHead( list, cell );
  return cell;
}

/* ********************************************************** */
/* 3D box class.
 *//* ******************************************************* */

/* create a 3D box. */
zBox3D *zBox3DCreate(zBox3D *box, const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, double depth, double width, double height)
{
  zVec3D ux, uy, uz;

  if( zVec3DNormalize( ax, 0, &ux ) == 0 ||
      zVec3DNormalize( ay, 0, &uy ) == 0 ||
      zVec3DNormalize( az, 0, &uz ) == 0 ||
      zIsTiny( zVec3DGrassmannProd( &ux, &uy, &uz ) ) ){ /* zero, parallel or coplanar axes */
    ZRUNERROR( ZEO_ERR_ELEM_DEG_BOX );
    return NULL;
  }
  zBox3DSetCenter( box, center );
  zBox3DSetAxis( box, 0, &ux );
  zBox3DSetAxis( box, 1, &uy );
  zBox3DSetAxis( box, 2, &uz );
  zBox3DSetDepth( box, fabs(depth) );
  zBox3DSetWidth( box, fabs(width) );
  zBox3DSetHeight( box, fabs(height) );
  return box;
}

/* initialize a 3D box. */
zBox3D *zBox3DInit(zBox3D *box)
{
  return zBox3DCreateAlign( box, ZVEC3DZERO, 0, 0, 0 );
}

/* allocate memory for a 3D box. */
ZDEF_ALLOC_FUNCTION( zBox3D )

/* copy a 3D box to another. */
zBox3D *zBox3DCopy(const zBox3D *src, zBox3D *dest)
{
  return zBox3DCreate( dest, zBox3DCenter(src),
    zBox3DAxis(src,0), zBox3DAxis(src,1), zBox3DAxis(src,2),
    zBox3DDepth(src), zBox3DWidth(src), zBox3DHeight(src) );
}

/* mirror a 3D box along an axis. */
zBox3D *zBox3DMirror(const zBox3D *src, zBox3D *dest, zAxis axis)
{
  zBox3DCopy( src, dest );
  zBox3DCenter(dest)->e[(int)axis] *= -1;
  zBox3DAxis(dest,0)->e[(int)axis] *= -1;
  zBox3DAxis(dest,1)->e[(int)axis] *= -1;
  zBox3DAxis(dest,2)->e[(int)axis] *= -1;
  zVec3DRevDRC( zBox3DAxis(dest,2) ); /* to keep the axes right-handed */
  return dest;
}

/* transform coordinates of a 3D box. */
zBox3D *zBox3DXform(const zBox3D *src, const zFrame3D *frame, zBox3D *dest)
{
  zXform3D( frame, zBox3DCenter(src), zBox3DCenter(dest) );
  zMulMat3DVec3D( zFrame3DAtt(frame), zBox3DAxis(src,zX), zBox3DAxis(dest,zX) );
  zMulMat3DVec3D( zFrame3DAtt(frame), zBox3DAxis(src,zY), zBox3DAxis(dest,zY) );
  zMulMat3DVec3D( zFrame3DAtt(frame), zBox3DAxis(src,zZ), zBox3DAxis(dest,zZ) );
  zBox3DSetDepth( dest, zBox3DDepth(src) );
  zBox3DSetWidth( dest, zBox3DWidth(src) );
  zBox3DSetHeight( dest, zBox3DHeight(src) );
  return dest;
}

/* inversely transform coordinates of a 3D box. */
zBox3D *zBox3DXformInv(const zBox3D *src, const zFrame3D *frame, zBox3D *dest)
{
  zXform3DInv( frame, zBox3DCenter(src), zBox3DCenter(dest) );
  zMulMat3DTVec3D( zFrame3DAtt(frame), zBox3DAxis(src,zX), zBox3DAxis(dest,zX) );
  zMulMat3DTVec3D( zFrame3DAtt(frame), zBox3DAxis(src,zY), zBox3DAxis(dest,zY) );
  zMulMat3DTVec3D( zFrame3DAtt(frame), zBox3DAxis(src,zZ), zBox3DAxis(dest,zZ) );
  zBox3DSetDepth( dest, zBox3DDepth(src) );
  zBox3DSetWidth( dest, zBox3DWidth(src) );
  zBox3DSetHeight( dest, zBox3DHeight(src) );
  return dest;
}

/* the closest point to a 3D box. The point is clamped in the frame of the box, and is outside of it if
 * it is moved. If the point is inside of the box, the closest point on the boundary and the negative
 * distance are found only when boundary is true. */
static double _zBox3DClosest(const zBox3D *box, const zVec3D *p, bool boundary, zVec3D *cp)
{
  zVec3D pl;
  double min, max, e, d;
  int i, imax = zX;

  zXform3DInv( &box->frame, p, &pl );
  for( i=zX; i<=zZ; i++ ){
    min =-0.5 * zBox3DSpan(box,(zAxis)i);
    max = 0.5 * zBox3DSpan(box,(zAxis)i);
    cp->e[i] = _zLimit( pl.e[i], min, max );
  }
  if( ( d = zVec3DDist( &pl, cp ) ) == 0 ){
    if( !boundary ){
      zVec3DCopy( p, cp );
      return 0;
    }
    for( d=-HUGE_VAL, i=zX; i<=zZ; i++ )
      if( ( e = fabs( pl.e[i] ) - 0.5 * zBox3DSpan(box,(zAxis)i) ) > d ){
        d = e;
        imax = i;
      }
    max = 0.5 * zBox3DSpan(box,(zAxis)imax);
    cp->e[imax] = pl.e[imax] < 0 ? -max : max;
  }
  zXform3DDRC( &box->frame, cp );
  return d;
}

/* the closest point from a 3D point to a 3D box. */
double zBox3DClosest(const zBox3D *box, const zVec3D *p, zVec3D *cp)
{
  return _zBox3DClosest( box, p, false, cp );
}

/* the signed closest point from a 3D point to a 3D box. */
double zBox3DSignedClosest(const zBox3D *box, const zVec3D *p, zVec3D *cp)
{
  return _zBox3DClosest( box, p, true, cp );
}

/* distance from a point to a 3D box. */
double zBox3DDistFromPoint(const zBox3D *box, const zVec3D *p)
{
  double d;

  return ( d = zBox3DSignedDistFromPoint( box, p ) ) > 0 ? d : 0;
}

/* the excesses of the coordinates of a point over a 3D box in its frame. */
static void _zBox3DExcess(const zBox3D *box, const zVec3D *p, double e[])
{
  zVec3D pl;
  int i;

  zXform3DInv( &box->frame, p, &pl );
  for( i=zX; i<=zZ; i++ )
    e[i] = fabs( pl.e[i] ) - 0.5 * zBox3DSpan(box,(zAxis)i);
}

/* signed distance from a point to a 3D box. */
double zBox3DSignedDistFromPoint(const zBox3D *box, const zVec3D *p)
{
  double e[3];

  _zBox3DExcess( box, p, e );
  return _zBox3DExcessSignedDist( e );
}

/* check if a point is inside of a box. */
bool zBox3DPointIsInside(const zBox3D *box, const zVec3D *p, double margin)
{
  double e[3];

  _zBox3DExcess( box, p, e );
  return _zBox3DExcessIsInside( e, margin );
}

/* volume of a 3D box. */
double zBox3DVolume(const zBox3D *box)
{
  return zBox3DDepth(box) * zBox3DWidth(box) * zBox3DHeight(box);
}

/* inertia tensor about barycenter of a 3D box from mass. */
zMat3D *zBox3DBaryInertiaMass(const zBox3D *box, double mass, zMat3D *inertia)
{
  zMat3D i;
  double xx, yy, zz, c;

  c = mass / 12;
  xx = zSqr( zBox3DDepth(box) ) * c;
  yy = zSqr( zBox3DWidth(box) ) * c;
  zz = zSqr( zBox3DHeight(box) ) * c;
  zMat3DCreate( &i,
    yy+zz, 0, 0,
    0, zz+xx, 0,
    0, 0, xx+yy );
  return zRotMat3D( zFrame3DAtt(&box->frame), &i, inertia );
}

/* inertia tensor about barycenter of a 3D box. */
zMat3D *zBox3DBaryInertia(const zBox3D *box, double density, zMat3D *inertia)
{
  return zBox3DBaryInertiaMass( box, density * zBox3DVolume( box ), inertia );
}

/* get vertex of a box. */
zVec3D *zBox3DVert(const zBox3D *box, int i, zVec3D *v)
{
  _zVec3DCreate( v,
    ( (i&0x1)^(i>>1&0x1) ) ? -0.5*zBox3DDepth(box) : 0.5*zBox3DDepth(box),
    (  i&0x2             ) ? -0.5*zBox3DWidth(box) : 0.5*zBox3DWidth(box),
    (  i&0x4             ) ? -0.5*zBox3DHeight(box): 0.5*zBox3DHeight(box) );
  return zXform3DDRC( &box->frame, v );
}

/* convert a 3D axis-aligned box to a general box. */
zBox3D *zAABox3DToBox3D(const zAABox3D *aab, zBox3D *box)
{
  zVec3DMid( &aab->max, &aab->min, zBox3DCenter(box) );
  zVec3DSub( &aab->max, &aab->min, &box->edgespan );
  zBox3DSetAxis( box, 0, ZVEC3DX );
  zBox3DSetAxis( box, 1, ZVEC3DY );
  zBox3DSetAxis( box, 2, ZVEC3DZ );
  return box;
}

/* compute a 3D axis-aligned bounding box of a 3D box. */
zAABox3D *zBox3DToAABox3D(const zBox3D *box, zAABox3D *aabox)
{
  zVec3D v;
  int i;

  zVec3DCreate( &aabox->min, HUGE_VAL, HUGE_VAL, HUGE_VAL );
  zVec3DCreate( &aabox->max,-HUGE_VAL,-HUGE_VAL,-HUGE_VAL );
  for( i=0; i<8; i++ ){
    zBox3DVert( box, i, &v );
    zAABox3DEnlarge( aabox, &v );
  }
  return aabox;
}

/* print a 3D box out to a file in a plottable format. */
void zBox3DValueFPrint(FILE *fp, const zBox3D *box)
{
  zVec3D v[8];
  int i;

  for( i=0; i<8; i++ )
    zBox3DVert( box, i, &v[i] );
  zVec3DValueNLFPrint( fp, &v[0] );
  zVec3DValueNLFPrint( fp, &v[1] );
  zVec3DValueNLFPrint( fp, &v[2] );
  zVec3DValueNLFPrint( fp, &v[3] );
  zVec3DValueNLFPrint( fp, &v[0] );
  zVec3DValueNLFPrint( fp, &v[4] );
  zVec3DValueNLFPrint( fp, &v[5] );
  zVec3DValueNLFPrint( fp, &v[6] );
  zVec3DValueNLFPrint( fp, &v[7] );
  zVec3DValueNLFPrint( fp, &v[4] );
  fprintf( fp, "\n" );
  zVec3DValueNLFPrint( fp, &v[1] );
  zVec3DValueNLFPrint( fp, &v[5] );
  fprintf( fp, "\n" );
  zVec3DValueNLFPrint( fp, &v[2] );
  zVec3DValueNLFPrint( fp, &v[6] );
  fprintf( fp, "\n" );
  zVec3DValueNLFPrint( fp, &v[3] );
  zVec3DValueNLFPrint( fp, &v[7] );
  fprintf( fp, "\n\n" );
}
