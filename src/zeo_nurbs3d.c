/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_nurbs3d - NURBS curve / surface.
 */

#include <zeo/zeo_nurbs3d.h>

/* check if a NURBS curve / surface is empty. */
static bool _zNURBS3DIsEmpty(const zNURBS3D *nurbs)
{
  return !nurbs->param[0].knot || !nurbs->param[1].knot || !zArray2Buf(&nurbs->cpnet);
}

/* allocate a NURBS curve / surface. */
bool zNURBS3DAlloc(zNURBS3D *nurbs, int size1, int size2, int order1, int order2)
{
  int i, j;

  zNURBS3DInit( nurbs );
  if( order1 < 0 || order2 < 0 || size1 <= order1 || size2 <= order2 ){
    ZRUNERROR( ZEO_ERR_NURBS_INVALID_ORDER );
    return false;
  }
  if( !zBSplineParamAlloc( &nurbs->param[0], order1, size1, 0 ) ||
      !zBSplineParamAlloc( &nurbs->param[1], order2, size2, 0 ) ){
    zNURBS3DDestroy( nurbs );
    return false;
  }
  zArray2Alloc( &nurbs->cpnet, zNURBS3DCPCell, size1, size2 );
  if( !zArray2Buf(&nurbs->cpnet) ){
    ZALLOCERROR();
    zNURBS3DDestroy( nurbs );
    return false;
  }
  zBSplineParamKnotInit( &nurbs->param[0] );
  zBSplineParamKnotInit( &nurbs->param[1] );
  for( i=0; i<size1; i++ )
    for( j=0; j<size2; j++ ){
      zNURBS3DSetWeight( nurbs, i, j, 1.0 );
      zVec3DZero( zNURBS3DCP(nurbs,i,j) );
    }
  return true;
}

/* initialize a NURBS curve / surface. */
zNURBS3D *zNURBS3DInit(zNURBS3D *nurbs)
{
  zBSplineParamInit( &nurbs->param[0] );
  zBSplineParamInit( &nurbs->param[1] );
  zArray2Init( &nurbs->cpnet );
  return nurbs;
}

/* destroy a NURBS curve / surface. */
void zNURBS3DDestroy(zNURBS3D *nurbs)
{
  zBSplineParamFree( &nurbs->param[0] );
  zBSplineParamFree( &nurbs->param[1] );
  zArray2Free( &nurbs->cpnet );
  zNURBS3DInit( nurbs );
}

/* copy a NURBS curve / surface. */
zNURBS3D *zNURBS3DCopy(const zNURBS3D *src, zNURBS3D *dest)
{
  if( !zBSplineParamCopy( &src->param[0], &dest->param[0] ) ||
      !zBSplineParamCopy( &src->param[1], &dest->param[1] ) ){
    return NULL;
  }
  if( zNURBS3DCPNum(src,0) != zNURBS3DCPNum(dest,0) ||
      zNURBS3DCPNum(src,1) != zNURBS3DCPNum(dest,1) ){
    ZRUNERROR( ZEO_ERR_NURBS_SIZEMISMATCH );
    return NULL;
  }
  memcpy( (void *)zArray2Buf(&dest->cpnet), (void *)zArray2Buf(&src->cpnet), zNURBS3DCPNum(src,0)*zNURBS3DCPNum(src,1)*sizeof(zNURBS3DCPCell) );
  return dest;
}

/* clone a NURBS curve / surface. */
zNURBS3D *zNURBS3DClone(const zNURBS3D *src, zNURBS3D *dest)
{
  if( !zNURBS3DAlloc( dest, zNURBS3DCPNum(src,0), zNURBS3DCPNum(src,1), zNURBS3DOrder(src,0), zNURBS3DOrder(src,1) ) )
    return NULL;
  return zNURBS3DCopy( src, dest );
}

/* mirror a NURBS curve / surface about specified axis.
 * The direction of the first parameter is reversed, since otherwise the normal vectors are directed to
 * the opposite side. A curve is not affected by it, since it has only one control point in the axis. */
zNURBS3D *zNURBS3DMirror(const zNURBS3D *src, zNURBS3D *dest, zAxis axis)
{
  int i, j, n;

  if( axis != zX && axis != zY && axis != zZ ){
    ZRUNERROR( ZEO_ERR_INVALID_AXIS, axis );
    return NULL;
  }
  if( !zNURBS3DClone( src, dest ) ) return NULL;
  n = zNURBS3DKnotNum(src,0);
  for( i=0; i<n; i++ )
    zNURBS3DSetKnot( dest, 0, i, zNURBS3DKnot(src,0,0) + zNURBS3DKnot(src,0,n-1) - zNURBS3DKnot(src,0,n-1-i) );
  n = zNURBS3DCPNum(src,0);
  for( i=0; i<n; i++ )
    for( j=0; j<zNURBS3DCPNum(src,1); j++ ){
      zNURBS3DSetWeight( dest, i, j, zNURBS3DWeight(src,n-1-i,j) );
      zNURBS3DSetCP( dest, i, j, zNURBS3DCP(src,n-1-i,j) );
      zNURBS3DCP(dest,i,j)->e[(int)axis] *= -1;
    }
  return dest;
}

/* transform control points of a NURBS curve / surface. */
zNURBS3D *zNURBS3DXform(const zNURBS3D *src, const zFrame3D *f, zNURBS3D *dest)
{
  int i, j;

  if( !zNURBS3DCopy( src, dest ) ) return NULL;
  for( i=0; i<zNURBS3DCPNum(dest,0); i++ )
    for( j=0; j<zNURBS3DCPNum(dest,1); j++ )
      zXform3D( f, zNURBS3DCP(src,i,j), zNURBS3DCP(dest,i,j) );
  return dest;
}

/* inversely transform control points of a NURBS curve / surface. */
zNURBS3D *zNURBS3DXformInv(const zNURBS3D *src, const zFrame3D *f, zNURBS3D *dest)
{
  int i, j;

  if( !zNURBS3DCopy( src, dest ) ) return NULL;
  for( i=0; i<zNURBS3DCPNum(dest,0); i++ )
    for( j=0; j<zNURBS3DCPNum(dest,1); j++ )
      zXform3DInv( f, zNURBS3DCP(src,i,j), zNURBS3DCP(dest,i,j) );
  return dest;
}

/* compute a vector on a NURBS curve / surface. */
zVec3D *zNURBS3DVec(const zNURBS3D *nurbs, double u, double v, zVec3D *p)
{
  int su, sv, i, j;
  double bu, bv, dv, den;
  zVec3D tmp;

  if( _zNURBS3DIsEmpty( nurbs ) ) return NULL;
  su = zBSplineParamSeg( &nurbs->param[0], u );
  sv = zBSplineParamSeg( &nurbs->param[1], v );
  zVec3DZero( p );
  for( den=0, i=su-zNURBS3DOrder(nurbs,0); i<=su; i++ ){
    bu = zBSplineParamBasis( &nurbs->param[0], u, i, zNURBS3DOrder(nurbs,0), su );
    zVec3DZero( &tmp );
    for( dv=0, j=sv-zNURBS3DOrder(nurbs,1); j<=sv; j++ ){
      dv += bv = zNURBS3DWeight(nurbs,i,j) * zBSplineParamBasis( &nurbs->param[1], v, j, zNURBS3DOrder(nurbs,1), sv );
      zVec3DCatDRC( &tmp, bv, zNURBS3DCP(nurbs,i,j) );
    }
    zVec3DCatDRC( p, bu, &tmp );
    den += bu * dv;
  }
  return zIsTiny(den) ? NULL : zVec3DDivDRC( p, den );
}

/* a 3D vector on a NURBS surface and the derivatives of it with respect to the parameters. */
static zVec3D *_zNURBS3DVecDiff(const zNURBS3D *nurbs, double u, double v, zVec3D *p, zVec3D *tu, zVec3D *tv)
{
  int su, sv, i, j;
  double bu, bv, dbu, dbv, dv, ddv, dubv, budv, den;
  zVec3D pv_tmp, dpv_tmp;

  if( _zNURBS3DIsEmpty( nurbs ) ) return NULL;
  su = zBSplineParamSeg( &nurbs->param[0], u );
  sv = zBSplineParamSeg( &nurbs->param[1], v );
  zVec3DZero( p );
  zVec3DZero( tu );
  zVec3DZero( tv );
  for( den=dubv=budv=0, i=su-zNURBS3DOrder(nurbs,0); i<=su; i++ ){
    bu = zBSplineParamBasis( &nurbs->param[0], u, i, zNURBS3DOrder(nurbs,0), su );
    dbu = zBSplineParamBasisDiff( &nurbs->param[0], u, i, zNURBS3DOrder(nurbs,0), su, 1 );
    zVec3DZero( &pv_tmp );
    zVec3DZero( &dpv_tmp );
    for( dv=ddv=0, j=sv-zNURBS3DOrder(nurbs,1); j<=sv; j++ ){
      dv += bv = zNURBS3DWeight(nurbs,i,j) * zBSplineParamBasis( &nurbs->param[1], v, j, zNURBS3DOrder(nurbs,1), sv );
      ddv += dbv = zNURBS3DWeight(nurbs,i,j) * zBSplineParamBasisDiff( &nurbs->param[1], v, j, zNURBS3DOrder(nurbs,1), sv, 1 );
      zVec3DCatDRC( &pv_tmp, bv, zNURBS3DCP(nurbs,i,j) );
      zVec3DCatDRC( &dpv_tmp, dbv, zNURBS3DCP(nurbs,i,j) );
    }
    zVec3DCatDRC( p, bu, &pv_tmp );
    zVec3DCatDRC( tu, dbu, &pv_tmp );
    zVec3DCatDRC( tv, bu, &dpv_tmp );
    dubv += dbu * dv;
    budv += bu * ddv;
    den += bu * dv;
  }
  if( zIsTiny(den) ) return NULL;
  zVec3DDivDRC( p, den );
  zVec3DCatDRC( tu, -dubv, p );
  zVec3DCatDRC( tv, -budv, p );
  zVec3DDivDRC( tu, den );
  zVec3DDivDRC( tv, den );
  return p;
}

/* a 3D vector on a NURBS surface and the normal and tangential vectors at it. */
zVec3D *zNURBS3DVecTSpace(const zNURBS3D *nurbs, double u, double v, zVec3D *p, zVec3D *n, zVec3D *t1, zVec3D *t2)
{
  zVec3D *tu, *tv, tu_tmp, tv_tmp;

  tu = t1 ? t1 : &tu_tmp;
  tv = t2 ? t2 : &tv_tmp;
  if( !_zNURBS3DVecDiff( nurbs, u, v, p, tu, tv ) ) return NULL;
  if( n ){
    zVec3DOuterProd( tu, tv, n );
    if( zVec3DIsTiny( n ) )
      zVec3DZero( n );
    else
      zVec3DNormalizeDRC( n, 0 );
  }
  if( t1 && !zVec3DIsTiny( t1 ) ) zVec3DNormalizeDRC( t1, 0 );
  if( t2 && !zVec3DIsTiny( t2 ) ) zVec3DNormalizeDRC( t2, 0 );
  return p;
}

/* number of samples of a parameter around a pole. */
#define ZNURBS3D_NORM_POLE_SAMPLE 16
/* number of samples of a parameter per control point to find the initial guess of the closest point. */
#define ZNURBS3D_CLOSEST_SAMPLE 2
/* maximum number of iterations to find the closest point. */
#define ZNURBS3D_CLOSEST_MAX_ITER 100

/* number of initial guesses of the closest point. */
#define ZNURBS3D_CLOSEST_INIT_NUM 4

/* the initial guesses of the parameters of the closest point of a 3D point on a NURBS surface, which
 * are the closest ones among sampled points on the surface, in order to avoid local minima. Only the
 * closest one is taken in each patch divided by the knots, so that the initial guesses are on
 * different patches, e.g., different faces of a box. Samples at the same position as one of the
 * initial guesses, e.g., a pole shared by patches, are skipped. It returns the number of the initial
 * guesses. */
static int _zNURBS3DClosestInit(const zNURBS3D *nurbs, const zVec3D *p, double u[], double v[])
{
  double us, vs, d, dmin[ZNURBS3D_CLOSEST_INIT_NUM];
  int i, j, k, l, n = 0, nu, nv, patch, pid[ZNURBS3D_CLOSEST_INIT_NUM];
  zVec3D q, qi[ZNURBS3D_CLOSEST_INIT_NUM];

  nu = ZNURBS3D_CLOSEST_SAMPLE * zNURBS3DCPNum(nurbs,0);
  nv = ZNURBS3D_CLOSEST_SAMPLE * zNURBS3DCPNum(nurbs,1);
  for( i=0; i<=nu; i++ ){
    us = zNURBS3DKnotS(nurbs,0) + ( zNURBS3DKnotE(nurbs,0) - zNURBS3DKnotS(nurbs,0) ) * i / nu;
    for( j=0; j<=nv; j++ ){
      vs = zNURBS3DKnotS(nurbs,1) + ( zNURBS3DKnotE(nurbs,1) - zNURBS3DKnotS(nurbs,1) ) * j / nv;
      if( !zNURBS3DVec( nurbs, us, vs, &q ) ) continue;
      d = zVec3DSqrDist( p, &q );
      patch = zBSplineParamSeg( &nurbs->param[0], us ) * zNURBS3DKnotNum(nurbs,1) + zBSplineParamSeg( &nurbs->param[1], vs );
      for( l=0; l<n; l++ ) /* a sample at the same position */
        if( zVec3DEqual( &q, &qi[l] ) ) break;
      if( l < n ) continue;
      for( l=0; l<n; l++ ) /* a sample in the same patch */
        if( pid[l] == patch ) break;
      if( l < n ){
        if( d >= dmin[l] ) continue;
        for( k=l; k<n-1; k++ ){ /* remove the old one */
          dmin[k] = dmin[k+1]; u[k] = u[k+1]; v[k] = v[k+1]; pid[k] = pid[k+1]; qi[k] = qi[k+1];
        }
        n--;
      }
      /* insert into the sorted list */
      for( k=n; k>0 && d<dmin[k-1]; k-- )
        if( k < ZNURBS3D_CLOSEST_INIT_NUM ){
          dmin[k] = dmin[k-1]; u[k] = u[k-1]; v[k] = v[k-1]; pid[k] = pid[k-1]; qi[k] = qi[k-1];
        }
      if( k < ZNURBS3D_CLOSEST_INIT_NUM ){
        dmin[k] = d; u[k] = us; v[k] = vs; pid[k] = patch; qi[k] = q;
        if( n < ZNURBS3D_CLOSEST_INIT_NUM ) n++;
      }
    }
  }
  return n;
}

/* the Hessian matrix of the half of the squared distance |p - s(u,v)|^2 with respect to the parameters,
 * where e = p - s, and su and sv are the derivatives of s. The second derivatives of s are computed by
 * the central differences of the first derivatives. */
static void _zNURBS3DClosestHess(const zNURBS3D *nurbs, double u, double v, const zVec3D *e, const zVec3D *su, const zVec3D *sv, double h[])
{
  double hu, hv, u1, u2, v1, v2;
  zVec3D s, su1, sv1, su2, sv2, d;

  hu = 1.0e-6 * ( zNURBS3DKnotE(nurbs,0) - zNURBS3DKnotS(nurbs,0) );
  hv = 1.0e-6 * ( zNURBS3DKnotE(nurbs,1) - zNURBS3DKnotS(nurbs,1) );
  h[0] = zVec3DSqrNorm( su );
  h[1] = zVec3DInnerProd( su, sv );
  h[2] = zVec3DSqrNorm( sv );
  u1 = _zMax( u - hu, zNURBS3DKnotS(nurbs,0) ); u2 = _zMin( u + hu, zNURBS3DKnotE(nurbs,0) );
  v1 = _zMax( v - hv, zNURBS3DKnotS(nurbs,1) ); v2 = _zMin( v + hv, zNURBS3DKnotE(nurbs,1) );
  if( _zNURBS3DVecDiff( nurbs, u1, v, &s, &su1, &sv1 ) && _zNURBS3DVecDiff( nurbs, u2, v, &s, &su2, &sv2 ) ){
    zVec3DSub( &su2, &su1, &d ); /* s_uu */
    h[0] -= zVec3DInnerProd( e, &d ) / ( u2 - u1 );
    zVec3DSub( &sv2, &sv1, &d ); /* s_uv */
    h[1] -= 0.5 * zVec3DInnerProd( e, &d ) / ( u2 - u1 );
  }
  if( _zNURBS3DVecDiff( nurbs, u, v1, &s, &su1, &sv1 ) && _zNURBS3DVecDiff( nurbs, u, v2, &s, &su2, &sv2 ) ){
    zVec3DSub( &sv2, &sv1, &d ); /* s_vv */
    h[2] -= zVec3DInnerProd( e, &d ) / ( v2 - v1 );
    zVec3DSub( &su2, &su1, &d ); /* s_uv */
    h[1] -= 0.5 * zVec3DInnerProd( e, &d ) / ( v2 - v1 );
  }
}

/* the descent of the closest point of a 3D point on a NURBS surface from an initial guess.
 * The squared distance f(u,v) = |p - s(u,v)|^2 is minimized by the Newton method with the
 * Levenberg-Marquardt damping from the initial guess, where s(u,v) is the point on the surface.
 * The step d of the parameters is the solution of ( H + lambda m I ) d = J^T ( p - s ), where
 * J = [ s_u s_v ], H is the Hessian matrix of f/2, and m is the mean of the diagonal elements of J^T J,
 * so that the degenerate case where s_u or s_v vanishes at a pole is also treated. The damping
 * factor lambda is increased until H + lambda m I is positive definite and the step decreases f.
 * At a pole, where the derivative with respect to a parameter vanishes, the iteration cannot choose
 * the direction to leave the pole. In this case, the parameter is sampled over the whole domain at the
 * other parameter slightly moved from the pole, and the closest one is taken.
 * The parameters are clamped in the domain. A step is accepted only if it decreases f.
 * Since the derivatives are discontinuous on knot lines, along which the surface may have creases,
 * the iteration can stall or zigzag on a knot line. Hence, steps of either of the parameters, which
 * move the point along the knot line, are also tried, and the best one is taken. Then, if no step
 * decreases f, steps in the positive and negative directions
 * of the parameters with decreasing sizes, since the descent direction computed from the derivatives
 * on one side of a knot line may be wrong on the other side. */
static double _zNURBS3DClosestDescent(const zNURBS3D *nurbs, const zVec3D *p, double *u, double *v)
{
  double un = 0, vn = 0, uk, vk, fk, a, b, c, gu, gv, m, det = 0, du, dv, f, fn, lambda, lambda0[3] = { 1.0e-3, 1.0e-3, 1.0e-3 }, h, uw, vw, hess[3];
  zVec3D s, su, sv, e, sn;
  int iter, k, i;
  bool accepted;

  uw = zNURBS3DKnotE(nurbs,0) - zNURBS3DKnotS(nurbs,0);
  vw = zNURBS3DKnotE(nurbs,1) - zNURBS3DKnotS(nurbs,1);
  if( !_zNURBS3DVecDiff( nurbs, *u, *v, &s, &su, &sv ) ) return HUGE_VAL;
  zVec3DSub( p, &s, &e );
  f = zVec3DSqrNorm( &e );
  for( iter=0; iter<ZNURBS3D_CLOSEST_MAX_ITER; iter++ ){
    _zNURBS3DClosestHess( nurbs, *u, *v, &e, &su, &sv, hess );
    a = hess[0];
    b = hess[1];
    c = hess[2];
    gu = zVec3DInnerProd( &su, &e );
    gv = zVec3DInnerProd( &sv, &e );
    if( ( m = 0.5 * ( zVec3DSqrNorm( &su ) + zVec3DSqrNorm( &sv ) ) ) == 0 ) break;
    /* the best of the three kinds of steps: k=0: both, k=1: u only, k=2: v only */
    for( accepted=false, fn=f, k=0; k<3; k++ )
      for( lambda=lambda0[k]; lambda<1.0e10; lambda*=10 ){
        if( ( k != 2 && a + lambda*m <= 0 ) || ( k != 1 && c + lambda*m <= 0 ) ||
            ( k == 0 && ( det = ( a + lambda*m ) * ( c + lambda*m ) - b*b ) <= 0 ) ) continue; /* not positive definite */
        du = k == 2 ? 0 : k == 1 ? gu / ( a + lambda*m ) : ( ( c + lambda*m ) * gu - b * gv ) / det;
        dv = k == 1 ? 0 : k == 2 ? gv / ( c + lambda*m ) : ( ( a + lambda*m ) * gv - b * gu ) / det;
        uk = zLimit( *u + du, zNURBS3DKnotS(nurbs,0), zNURBS3DKnotE(nurbs,0) );
        vk = zLimit( *v + dv, zNURBS3DKnotS(nurbs,1), zNURBS3DKnotE(nurbs,1) );
        if( !zNURBS3DVec( nurbs, uk, vk, &sn ) ) continue;
        if( ( fk = zVec3DSqrDist( p, &sn ) ) < f ){
          lambda0[k] = _zMax( lambda * 0.1, 1.0e-10 ); /* the damping factor of each kind of steps */
          if( fk < fn ){
            accepted = true;
            un = uk; vn = vk; fn = fk;
          }
          break;
        }
      }
    if( !accepted ) /* leaving a pole */
      for( k=0; k<2 && !accepted; k++ ){
        if( zVec3DNorm( k == 0 ? &su : &sv ) > zTOL * zVec3DNorm( k == 0 ? &sv : &su ) ) continue;
        for( h=1.0e-6; h<1 && !accepted; h*=10 )
          for( i=0; i<ZNURBS3D_NORM_POLE_SAMPLE; i++ ){
            un = k == 0 ? zNURBS3DKnotS(nurbs,0) + uw * ( i + 0.5 ) / ZNURBS3D_NORM_POLE_SAMPLE :
              *u + h * ( 0.5 * ( zNURBS3DKnotS(nurbs,0) + zNURBS3DKnotE(nurbs,0) ) - *u );
            vn = k == 1 ? zNURBS3DKnotS(nurbs,1) + vw * ( i + 0.5 ) / ZNURBS3D_NORM_POLE_SAMPLE :
              *v + h * ( 0.5 * ( zNURBS3DKnotS(nurbs,1) + zNURBS3DKnotE(nurbs,1) ) - *v );
            if( zNURBS3DVec( nurbs, un, vn, &sn ) && ( fn = zVec3DSqrDist( p, &sn ) ) < f ){
              accepted = true;
              break;
            }
          }
      }
    if( !accepted ){ /* pattern search */
      for( h=1.0e-2; h>zTOL && !accepted; h*=0.1 )
        for( k=0; k<4; k++ ){
          un = zLimit( *u + ( k == 0 ? h : k == 1 ? -h : 0 ) * uw, zNURBS3DKnotS(nurbs,0), zNURBS3DKnotE(nurbs,0) );
          vn = zLimit( *v + ( k == 2 ? h : k == 3 ? -h : 0 ) * vw, zNURBS3DKnotS(nurbs,1), zNURBS3DKnotE(nurbs,1) );
          if( zNURBS3DVec( nurbs, un, vn, &sn ) && ( fn = zVec3DSqrDist( p, &sn ) ) < f ){
            accepted = true;
            break;
          }
        }
    }
    if( !accepted ) break; /* no step decreases the distance */
    *u = un;
    *v = vn;
    f = fn;
    if( !_zNURBS3DVecDiff( nurbs, *u, *v, &s, &su, &sv ) ) break;
    zVec3DSub( p, &s, &e );
    /* converged if the error vector is perpendicular to the both tangent vectors */
    if( zSqr( zVec3DInnerProd( &su, &e ) ) <= zTOL * zTOL * zVec3DSqrNorm( &su ) * f &&
        zSqr( zVec3DInnerProd( &sv, &e ) ) <= zTOL * zTOL * zVec3DSqrNorm( &sv ) * f ) break;
  }
  return f;
}

/* closest point of a 3D point on a NURBS surface, which is the best of those found by the descent
 * from the initial guesses. */
double zNURBS3DClosest(const zNURBS3D *nurbs, const zVec3D *p, zVec3D *nn, double *u, double *v)
{
  double utmp, vtmp, ui[ZNURBS3D_CLOSEST_INIT_NUM], vi[ZNURBS3D_CLOSEST_INIT_NUM], f, fmin = HUGE_VAL;
  int i, n;

  if( !u ) u = &utmp;
  if( !v ) v = &vtmp;
  if( _zNURBS3DIsEmpty( nurbs ) ) return HUGE_VAL;
  *u = 0.5 * ( zNURBS3DKnotS(nurbs,0) + zNURBS3DKnotE(nurbs,0) );
  *v = 0.5 * ( zNURBS3DKnotS(nurbs,1) + zNURBS3DKnotE(nurbs,1) );
  n = _zNURBS3DClosestInit( nurbs, p, ui, vi );
  for( i=0; i<n; i++ )
    if( ( f = _zNURBS3DClosestDescent( nurbs, p, &ui[i], &vi[i] ) ) < fmin ){
      fmin = f;
      *u = ui[i];
      *v = vi[i];
    }
  if( !zNURBS3DVec( nurbs, *u, *v, nn ) ) return HUGE_VAL;
  return zVec3DDist( p, nn );
}

/* the normal vector of a NURBS surface around given parameters. It is the sum of the normal vectors
 * at four parameters slightly apart from the given ones, which coincides with the normal vector on a
 * smooth part, and bisects the normal vectors of the both sides on a crease along a knot line.
 * At a pole, where the derivative of the position with respect to a parameter vanishes, normal
 * vectors are defined in all directions around it. In this case, the sum of the normal vectors at
 * the parameters slightly moved from the pole along the other parameter, which are sampled over the
 * whole domain of the former parameter, is taken. */
static zVec3D *_zNURBS3DNorm(const zNURBS3D *nurbs, double u, double v, zVec3D *n)
{
  double ws[2], wc[2], d[2], q[2];
  zVec3D p, ni, t[2];
  int i, k;

  for( k=0; k<2; k++ ){
    ws[k] = zNURBS3DKnotE(nurbs,k) - zNURBS3DKnotS(nurbs,k);
    wc[k] = 0.5 * ( zNURBS3DKnotS(nurbs,k) + zNURBS3DKnotE(nurbs,k) );
    d[k] = 1.0e-8 * ws[k];
  }
  zVec3DZero( n );
  if( !_zNURBS3DVecDiff( nurbs, u, v, &p, &t[0], &t[1] ) ) return n;
  for( k=0; k<2; k++ ) /* a pole where the derivative with respect to the k-th parameter vanishes */
    if( zVec3DNorm( &t[k] ) <= zTOL * zVec3DNorm( &t[1-k] ) ){
      q[1-k] = ( k == 0 ? v : u ) + 1.0e-6 * ( wc[1-k] - ( k == 0 ? v : u ) );
      for( i=0; i<ZNURBS3D_NORM_POLE_SAMPLE; i++ ){
        q[k] = zNURBS3DKnotS(nurbs,k) + ws[k] * ( i + 0.5 ) / ZNURBS3D_NORM_POLE_SAMPLE;
        if( zNURBS3DVecNorm( nurbs, q[0], q[1], &p, &ni ) ) zVec3DAddDRC( n, &ni );
      }
      return n;
    }
  for( i=0; i<4; i++ )
    if( zNURBS3DVecNorm( nurbs,
          zLimit( u + ( i & 1 ? d[0] : -d[0] ), zNURBS3DKnotS(nurbs,0), zNURBS3DKnotE(nurbs,0) ),
          zLimit( v + ( i & 2 ? d[1] : -d[1] ), zNURBS3DKnotS(nurbs,1), zNURBS3DKnotE(nurbs,1) ), &p, &ni ) )
      zVec3DAddDRC( n, &ni );
  return n;
}

/* distance from a 3D point to a NURBS surface. */
double zNURBS3DDistFromPoint(const zNURBS3D *nurbs, const zVec3D *p)
{
  zVec3D cp;
  return zNURBS3DClosest( nurbs, p, &cp, NULL, NULL );
}

/* signed distance from a 3D point to a NURBS surface. */
double zNURBS3DSignedDistFromPoint(const zNURBS3D *nurbs, const zVec3D *p)
{
  zVec3D cp, n, e;
  double u, v, d;

  if( ( d = zNURBS3DClosest( nurbs, p, &cp, &u, &v ) ) == HUGE_VAL ) return d;
  _zNURBS3DNorm( nurbs, u, v, &n );
  zVec3DSub( p, &cp, &e );
  return zVec3DInnerProd( &e, &n ) < 0 ? -d : d;
}

/* check if a 3D point is inside of a NURBS surface. */
bool zNURBS3DPointIsInside(const zNURBS3D *nurbs, const zVec3D *p, double margin)
{
  return zNURBS3DSignedDistFromPoint( nurbs, p ) < margin;
}

/* a vertex projected onto an axis */
typedef struct{
  double s;
  int id;
} _zNURBS3DVertProj;

/* compare projected vertices. */
static int _zNURBS3DVertProjCmp(const void *v1, const void *v2)
{
  double s1, s2;

  s1 = ((const _zNURBS3DVertProj*)v1)->s;
  s2 = ((const _zNURBS3DVertProj*)v2)->s;
  if( s1 < s2 ) return -1;
  if( s1 > s2 ) return 1;
  return ((const _zNURBS3DVertProj*)v1)->id - ((const _zNURBS3DVertProj*)v2)->id;
}

/* merge vertices at the same position, which appear at poles and seams of a surface.
 * The distinct vertices are packed at the head of vert in the original order. The new identifier of the
 * i-th vertex is stored in id[i].
 * The vertices are sorted by their projections onto an axis, so that only those with close projections
 * have to be compared. The axis is not aligned with edges of typical shapes in order to avoid that a lot
 * of vertices are projected onto the same point.
 * The number of distinct vertices is returned. If it fails to allocate memory, -1 is returned. */
static int _zNURBS3DMergeVert(zVec3D vert[], int n, int id[])
{
  const double ax = 0.4871903, ay = 0.6128317, az = 0.6221569; /* almost unit */
  _zNURBS3DVertProj *proj;
  double tol = 0;
  int i, j, k, count = 0;

  if( !( proj = zAlloc( _zNURBS3DVertProj, n ) ) ){
    ZALLOCERROR();
    return -1;
  }
  for( i=0; i<n; i++ ){
    proj[i].s = ax * vert[i].c.x + ay * vert[i].c.y + az * vert[i].c.z;
    proj[i].id = i;
    id[i] = -1;
    for( k=0; k<3; k++ )
      if( fabs( vert[i].e[k] ) > tol ) tol = fabs( vert[i].e[k] );
  }
  tol *= zTOL;
  qsort( proj, n, sizeof(_zNURBS3DVertProj), _zNURBS3DVertProjCmp );
  /* id is temporarily the original identifier of the representative of vertices at the same position */
  for( i=0; i<n; i++ ){
    if( id[proj[i].id] >= 0 ) continue;
    for( j=i; j<n && proj[j].s - proj[i].s <= 2*tol; j++ )
      if( id[proj[j].id] < 0 && zVec3DDist( &vert[proj[i].id], &vert[proj[j].id] ) <= tol )
        id[proj[j].id] = proj[i].id;
  }
  /* renumber vertices in the original order, where proj is reused to store new identifiers */
  for( i=0; i<n; i++ ) proj[i].id = -1;
  for( i=0; i<n; i++ ){
    if( proj[id[i]].id < 0 ){
      proj[id[i]].id = count;
      if( count != i ) zVec3DCopy( &vert[i], &vert[count] );
      count++;
    }
    id[i] = proj[id[i]].id;
  }
  free( proj );
  return count;
}

/* add a face to a polyhedron, if its vertices are different from each other. If ph is the null pointer,
 * only the number of faces is counted. */
static void _zNURBS3DAddFace(zPH3D *ph, int *num, int v1, int v2, int v3)
{
  if( v1 == v2 || v2 == v3 || v3 == v1 ) return;
  if( ph )
    zTri3DCreate( zPH3DFace(ph,*num), zPH3DVert(ph,v1), zPH3DVert(ph,v2), zPH3DVert(ph,v3) );
  (*num)++;
}

/* add faces of all patches of a sliced NURBS surface to a polyhedron. The number of faces is returned. */
static int _zNURBS3DAddFaceAll(const zNURBS3D *nurbs, const int id[], zPH3D *ph)
{
  const int *id2;
  int i, j, num = 0;

  for( i=0; i<zNURBS3DSlice(nurbs,0); i++, id=id2 ){
    id2 = id + zNURBS3DSlice(nurbs,1) + 1;
    for( j=0; j<zNURBS3DSlice(nurbs,1); j++ ){
      _zNURBS3DAddFace( ph, &num, id[j], id2[j], id2[j+1] );
      _zNURBS3DAddFace( ph, &num, id[j], id2[j+1], id[j+1] );
    }
  }
  return num;
}

/* convert NURBS surface to a polyhedron. */
zPH3D *zNURBS3DToPH(const zNURBS3D *nurbs, zPH3D *ph)
{
  zVec3D *vert;
  int *id;
  int i, j, k, n;
  double u;
  zPH3D *ret = NULL;

  zPH3DInit( ph );
  if( _zNURBS3DIsEmpty( nurbs ) ){
    ZRUNERROR( ZEO_ERR_NURBS_EMPTY );
    return NULL;
  }
  n = ( zNURBS3DSlice(nurbs,0) + 1 ) * ( zNURBS3DSlice(nurbs,1) + 1 );
  vert = zAlloc( zVec3D, n );
  id = zAlloc( int, n );
  if( !vert || !id ){
    ZALLOCERROR();
    goto TERMINATE;
  }
  for( k=0, i=0; i<=zNURBS3DSlice(nurbs,0); i++ ){
    u = zNURBS3DKnotSlice( nurbs, 0, i );
    for( j=0; j<=zNURBS3DSlice(nurbs,1); j++ )
      if( !zNURBS3DVec( nurbs, u, zNURBS3DKnotSlice(nurbs,1,j), &vert[k++] ) ){
        ZRUNERROR( ZEO_ERR_NURBS_INVALID_WEIGHT );
        goto TERMINATE;
      }
  }
  if( ( n = _zNURBS3DMergeVert( vert, n, id ) ) < 0 ||
      !zPH3DAlloc( ph, n, _zNURBS3DAddFaceAll( nurbs, id, NULL ) ) ) goto TERMINATE;
  for( i=0; i<n; i++ )
    zVec3DCopy( &vert[i], zPH3DVert(ph,i) );
  _zNURBS3DAddFaceAll( nurbs, id, ph );
  ret = ph;

 TERMINATE:
  free( vert );
  free( id );
  return ret;
}

/* create a NURBS surface by revolving a profile elliptically. */
zNURBS3D *zNURBS3DCreateRevolution(zNURBS3D *nurbs, const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, const double r[], const double z[], const double w[], int n, int order, const double knot[])
{
  /* a unit circle */
  const double cx[] = { 1, 1, 0,-1,-1,-1, 0, 1, 1 };
  const double cy[] = { 0, 1, 1, 1, 0,-1,-1,-1, 0 };
  const double cknot[] = { 0, 0, 0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1, 1, 1 };
  zVec3D *cp;
  int i, j;

  if( !zNURBS3DAlloc( nurbs, 9, n, 2, order ) ) return NULL;
  for( i=0; i<9; i++ )
    for( j=0; j<n; j++ ){
      cp = zNURBS3DCP(nurbs,i,j);
      zVec3DCat( center, r[j]*cx[i], ax, cp );
      zVec3DCatDRC( cp, r[j]*cy[i], ay );
      zVec3DCatDRC( cp, z[j], az );
      zNURBS3DSetWeight( nurbs, i, j, ( zIsEven(i) ? 1.0 : 1.0/sqrt(2) ) * ( w ? w[j] : 1.0 ) );
    }
  for( i=0; i<zNURBS3DKnotNum(nurbs,0); i++ )
    zNURBS3DSetKnot( nurbs, 0, i, cknot[i] );
  if( knot )
    for( i=0; i<zNURBS3DKnotNum(nurbs,1); i++ )
      zNURBS3DSetKnot( nurbs, 1, i, knot[i] );
  return nurbs;
}

/* create a NURBS surface that represents a torus. */
zNURBS3D *zNURBS3DCreateTorus(zNURBS3D *nurbs, const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, double rring, double rsection)
{
  const double knot[] = { 0, 0, 0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1, 1, 1 };
  double r[9], z[9], w[9];
  int j;

  for( j=0; j<9; j++ ){
    r[j] = rring + ( j == 2 || j == 6 ? 0 : j >= 3 && j <= 5 ? -rsection : rsection );
    z[j] = j % 4 == 0 ? 0 : j < 4 ? rsection : -rsection;
    w[j] = zIsEven(j) ? 1.0 : 1.0/sqrt(2);
  }
  return zNURBS3DCreateRevolution( nurbs, center, ax, ay, az, r, z, w, 9, 2, knot );
}

/* parse ZTK format */

static zVec _zNURBS3DKnotFromZTK(zNURBS3D *nurbs, int id, ZTK *ztk)
{
  if( nurbs->param[id].knot ){
    ZRUNWARN( ZEO_ERR_NURBS_KNOTALREADY );
    zVecFree( nurbs->param[id].knot );
  }
  return ( nurbs->param[id].knot = zVecFromZTK( ztk ) );
}

static void *_zNURBS3DUKnotFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  return _zNURBS3DKnotFromZTK( (zNURBS3D *)obj, 0, ztk ) ? obj : NULL;
}
static void *_zNURBS3DVKnotFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  return _zNURBS3DKnotFromZTK( (zNURBS3D *)obj, 1, ztk ) ? obj : NULL;
}
static void *_zNURBS3DSliceFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  zNURBS3DSlice((zNURBS3D*)obj,0) = ZTKInt( ztk );
  zNURBS3DSlice((zNURBS3D*)obj,1) = ZTKInt( ztk );
  return obj;
}
static void *_zNURBS3DSizeFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  int size1, size2;
  if( zNURBS3DCPNum((zNURBS3D*)obj,0) > 0 || zNURBS3DCPNum((zNURBS3D*)obj,1) > 0 ){
    ZRUNWARN( ZEO_ERR_NURBS_CPALREADY );
    zArray2Free( &((zNURBS3D*)obj)->cpnet );
  }
  size1 = ZTKInt( ztk );
  size2 = ZTKInt( ztk );
  zArray2Alloc( &((zNURBS3D*)obj)->cpnet, zNURBS3DCPCell, size1, size2 );
  return zArray2RowSize(&((zNURBS3D*)obj)->cpnet) == size1 &&
         zArray2ColSize(&((zNURBS3D*)obj)->cpnet) == size2 ? obj : NULL;
}
static void *_zNURBS3DCPFromZTK(void *obj, int i, void *arg, ZTK *ztk){
  int j, k;
  j = ZTKInt( ztk );
  k = ZTKInt( ztk );
  if( !zArray2PosIsValid( &((zNURBS3D*)obj)->cpnet, j, k ) ){
    ZRUNERROR( ZEO_ERR_NURBS_INVALID_CP );
    return NULL;
  }
  zNURBS3DSetWeight( ((zNURBS3D*)obj), j, k, ZTKDouble(ztk) );
  zVec3DFromZTK( zNURBS3DCP(((zNURBS3D*)obj),j,k), ztk );
  return obj;
}

static bool _zNURBS3DUKnotFPrint(FILE *fp, int i, const void *obj){
  if( zVecSize(((zNURBS3D*)obj)->param[0].knot) <= 0 ) return false;
  zVecFPrint( fp, ((zNURBS3D*)obj)->param[0].knot );
  return true;
}
static bool _zNURBS3DVKnotFPrint(FILE *fp, int i, const void *obj){
  if( zVecSize(((zNURBS3D*)obj)->param[1].knot) <= 0 ) return false;
  zVecFPrint( fp, ((zNURBS3D*)obj)->param[1].knot );
  return true;
}
static bool _zNURBS3DSliceFPrint(FILE *fp, int i, const void *obj){
  fprintf( fp, "%d %d\n", zNURBS3DSlice((zNURBS3D*)obj,0), zNURBS3DSlice((zNURBS3D*)obj,1) );
  return true;
}
static bool _zNURBS3DSizeFPrint(FILE *fp, int i, const void *obj){
  fprintf( fp, "%d %d\n", zNURBS3DCPNum((zNURBS3D*)obj,0), zNURBS3DCPNum((zNURBS3D*)obj,1) );
  return true;
}

static const ZTKPrp __ztk_prp_nurbs[] = {
  { ZTK_KEY_ZEO_NURBS_UKNOT, 1, _zNURBS3DUKnotFromZTK, _zNURBS3DUKnotFPrint },
  { ZTK_KEY_ZEO_NURBS_VKNOT, 1, _zNURBS3DVKnotFromZTK, _zNURBS3DVKnotFPrint },
  { ZTK_KEY_ZEO_NURBS_SIZE,  1, _zNURBS3DSizeFromZTK, _zNURBS3DSizeFPrint },
  { ZTK_KEY_ZEO_NURBS_CP,   -1, _zNURBS3DCPFromZTK, NULL },
  { ZTK_KEY_ZEO_NURBS_SLICE, 1, _zNURBS3DSliceFromZTK, _zNURBS3DSliceFPrint },
};

/* determine the order of a 3D NURBS in an axis from the numbers of knots and control points.
 * The order can be zero only if there is only one control point in the axis, namely, for a curve. */
static bool _zNURBS3DFindOrder(zNURBS3D *nurbs, int i)
{
  int order;

  order = zNURBS3DKnotNum(nurbs,i) - zNURBS3DCPNum(nurbs,i) - 1;
  if( order >= zNURBS3DCPNum(nurbs,i) || order < ( zNURBS3DCPNum(nurbs,i) == 1 ? 0 : 1 ) ){
    ZRUNERROR( ZEO_ERR_NURBS_INVALID_ORDER );
    return false;
  }
  zNURBS3DOrder(nurbs,i) = order;
  return true;
}

/* read a 3D NURBS from a ZTK format processor. */
zNURBS3D *zNURBS3DFromZTK(zNURBS3D *nurbs, ZTK *ztk)
{
  zNURBS3DInit( nurbs );
  zNURBS3DSetSlice( nurbs, ZM_BSPLINE_DEFAULT_SLICE, ZM_BSPLINE_DEFAULT_SLICE );
  if( !_ZTKEvalKey( nurbs, NULL, ztk, __ztk_prp_nurbs ) ) goto ZNURBS3D_FROMZTK_ERROR;
  if( _zNURBS3DIsEmpty( nurbs ) ){
    ZRUNERROR( ZEO_ERR_NURBS_EMPTY );
    goto ZNURBS3D_FROMZTK_ERROR;
  }
  if( _zNURBS3DFindOrder( nurbs, 0 ) && _zNURBS3DFindOrder( nurbs, 1 ) ) return nurbs;

 ZNURBS3D_FROMZTK_ERROR:
  zNURBS3DDestroy( nurbs );
  return NULL;
}

/* print out a 3D NURBS to a file. */
void zNURBS3DFPrintZTK(FILE *fp, const zNURBS3D *nurbs)
{
  int i, j;

  _ZTKPrpKeyFPrint( fp, (void*)nurbs, __ztk_prp_nurbs );
  for( i=0; i<zNURBS3DCPNum(nurbs,0); i++ )
    for( j=0; j<zNURBS3DCPNum(nurbs,1); j++ ){
      fprintf( fp, "%s: %d %d %.12g ", ZTK_KEY_ZEO_NURBS_CP, i, j, zNURBS3DWeight(nurbs,i,j) );
      zVec3DFPrint( fp, zNURBS3DCP(nurbs,i,j) );
    }
}
