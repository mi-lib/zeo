/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_render_optic - rendering: optical properties
 */

#ifndef __ZEO_RENDER_OPTIC_H__
#define __ZEO_RENDER_OPTIC_H__

#include <zeo/zeo_render_color.h>

/*! \struct zOpticalInfo
 * \brief optical characteristic parameters
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zOpticalInfo ){
  Z_NAMED_CLASS;
  zRGB ambient;        /*!< \brief coefficients of reflection for ambient */
  zRGB diffuse;        /*!< \brief coefficients of diffuse reflection */
  zRGB specular;       /*!< \brief coefficients of specular reflection */
  zRGB reflectivity;   /*!< \brief reflectivity of the surroundings at normal incidence */
  double roughness;    /*!< \brief roughness (0 for a perfectly smooth surface, 1 for a fully rough one) */
  double opacity;      /*!< \brief opacity (1 for opaque, 0 for fully transparent) */
  double transmission; /*!< \brief transmission (ratio of light passing through the inside) */
  double ior;          /*!< \brief index of refraction (1 for no refraction) */
#ifdef __cplusplus
  zOpticalInfo();
  zOpticalInfo(const zOpticalInfo &) = delete;
  zOpticalInfo(zOpticalInfo &&src) noexcept;
  zOpticalInfo &operator=(const zOpticalInfo &) = delete;
  ~zOpticalInfo();
  zOpticalInfo *init();
  void destroy();
  zOpticalInfo *create(float ar, float ag, float ab, float dr, float dg, float db, float sr, float sg, float sb, double roughness, double opacity, char *name);
  zOpticalInfo *create(float red, float green, float blue, char *name);
  zOpticalInfo *create(float red, float green, float blue);
  zRGB *setAmbient(float red, float green, float blue);
  zRGB *setDiffuse(float red, float green, float blue);
  zRGB *setSpecular(float red, float green, float blue);
  zRGB *setReflectivity(float red, float green, float blue);
  double setRoughness(double roughness);
  double setOpacity(double opacity);
  double setTransmission(double transmission);
  double setIOR(double ior);
  double setShininess(double shininess);
  double shininess() const;
  zOpticalInfo *copy(zOpticalInfo *dest) const;
  zOpticalInfo *copy(zOpticalInfo &dest) const;
  zOpticalInfo *clone(zOpticalInfo *dest) const;
  zOpticalInfo *clone(zOpticalInfo &dest) const;
  zOpticalInfo *multiply(const zOpticalInfo *oi1, const zOpticalInfo *oi2);
  zOpticalInfo *blend(const zOpticalInfo *oi1, const zOpticalInfo *oi2, double ratio);
#endif /* __cplusplus */
};

__BEGIN_DECLS

/*! \brief set optical parameters.
 *
 * zOpticalInfoSetAmbient(), zOpticalInfoSetDiffuse() and zOpticalInfoSetSpecular() set the coefficients
 * of ambient, diffuse and specular reflections of a set of optical parameters \a o for \a r, \a g and
 * \a b, respectively.
 * zOpticalInfoSetReflectivity() sets the reflectivity of \a o for \a r, \a g and \a b. The reflectivity
 * is the ratio of the reflected image of the surroundings at normal incidence (F0 in Schlick's
 * approximation), which is independent of the specular reflection of light sources. A renderer may
 * apply the Fresnel effect, or use it as a constant ratio.
 * zOpticalInfoSetRoughness() sets the roughness of \a o for \a r.
 * zOpticalInfoSetOpacity() sets the opacity of \a o for \a a.
 * zOpticalInfoSetTransmission() sets the transmission of \a o for \a t. The transmission is the ratio
 * of light passing through the inside of an object, which is refracted (e.g. glass and water). It is
 * independent of the opacity, which is the coverage of the surface blended with the background as it
 * is (e.g. a semi-transparent display and a net).
 * Each value is limited within [0,1].
 * zOpticalInfoSetIOR() sets the index of refraction of \a o for \a n, which is relative to the vacuum
 * (or the air). A value less than 1 is regarded as 1, namely, no refraction. The index of refraction
 * is independent of the reflectivity (a reflectivity of a dielectric is given by zIORToReflectivity()).
 * \return
 * zOpticalInfoSetAmbient(), zOpticalInfoSetDiffuse(), zOpticalInfoSetSpecular() and
 * zOpticalInfoSetReflectivity() return a pointer to the set coefficients.
 * zOpticalInfoSetRoughness(), zOpticalInfoSetOpacity(), zOpticalInfoSetTransmission() and
 * zOpticalInfoSetIOR() return the set value.
 */
#define zOpticalInfoSetAmbient(o,r,g,b)  zRGBSet( &(o)->ambient, r, g, b )
#define zOpticalInfoSetDiffuse(o,r,g,b)  zRGBSet( &(o)->diffuse, r, g, b )
#define zOpticalInfoSetSpecular(o,r,g,b) zRGBSet( &(o)->specular, r, g, b )
#define zOpticalInfoSetReflectivity(o,r,g,b) zRGBSet( &(o)->reflectivity, r, g, b )
#define zOpticalInfoSetRoughness(o,r)    ( (o)->roughness = zLimit( r, 0, 1 ) )
#define zOpticalInfoSetOpacity(o,a)      ( (o)->opacity = zLimit( a, 0, 1 ) )
#define zOpticalInfoSetTransmission(o,t) ( (o)->transmission = zLimit( t, 0, 1 ) )
#define zOpticalInfoSetIOR(o,n)          ( (o)->ior = zMax( n, 1 ) )

/*! \brief set and get the shininess of optical parameters.
 *
 * zOpticalInfoSetShininess() sets the roughness of a set of optical parameters \a o converted from
 * the shininess \a n by zShininessToRoughness().
 * \return
 * zOpticalInfoSetShininess() returns the set roughness.
 * zOpticalInfoShininess() returns the shininess of a set of optical parameters \a o converted from the
 * roughness by zRoughnessToShininess().
 * \sa
 * zShininessToRoughness, zRoughnessToShininess
 */
#define zOpticalInfoSetShininess(o,n) zOpticalInfoSetRoughness( o, zShininessToRoughness( n ) )
#define zOpticalInfoShininess(o)      zRoughnessToShininess( (o)->roughness )

/*! \brief create, initialize, copy and destroy a set of optical parameters.
 *
 * zOpticalInfoCreate() creates a set of optical parameters \a oi.
 * \a ar, \a ag and \a ab are for coefficients of ambient reflection.
 * \a dr, \a dg and \a db are for coefficients of diffuse reflection.
 * \a sr, \a sg and \a sb are for coefficients of specular reflection.
 * \a roughness is the perceptual roughness of the surface in [0,1], which is 0 for a perfectly smooth
 * surface and 1 for a fully rough one.
 * \a opacity is the opacity, which is 1 for an opaque surface and 0 for a fully transparent one.
 * \a name is a name of the optical set, which is not mandatory (the null pointer works).
 * Each value except \a name is limited within [0,1].
 * The reflectivity and the transmission are set for zero (no reflection of the surroundings and no
 * transmission), and the index of refraction is set for 1 (no refraction). Use
 * zOpticalInfoSetReflectivity(), zOpticalInfoSetTransmission() and zOpticalInfoSetIOR() to set them.
 *
 * zOpticalInfoInit() initializes a set of optical parameters \a oi. The coefficients of ambient,
 * diffuse and specular reflections are set for white (1,1,1), the reflectivity and the transmission
 * are set for zero, and the roughness, the opacity and the index of refraction are set for 1.
 *
 * zOpticalInfoCopy() copies a set of optical parameters \a src to \a dest.
 *
 * zOpticalInfoDestroy() destroys a set of optical parameters \a oi.
 * \return
 * zOpticalInfoCreate() and zOpticalInfoInit() return a pointer \a oi.
 *
 * zOpticalInfoCopy() returns a pointer \a dest.
 *
 * zOpticalInfoDestroy() returns no value.
 */
__ZEO_EXPORT zOpticalInfo *zOpticalInfoCreate(zOpticalInfo *oi, float ar, float ag, float ab, float dr, float dg, float db, float sr, float sg, float sb, double roughness, double opacity, char *name);
#define zOpticalInfoCreateSimple(o,r,g,b,n) \
  zOpticalInfoCreate( (o), 0.5*r, 0.5*g, 0.5*b, r, g, b, 0, 0, 0, 1, 1, (n) )
#define zOpticalInfoInit(o) \
  zOpticalInfoCreate( (o), 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, NULL )
__ZEO_EXPORT zOpticalInfo *zOpticalInfoCopy(const zOpticalInfo *src, zOpticalInfo *dest);
__ZEO_EXPORT zOpticalInfo *zOpticalInfoClone(const zOpticalInfo *src, zOpticalInfo *dest);
#define zOpticalInfoDestroy(o) do{\
  zNameFree(o);\
  zOpticalInfoInit(o);\
} while(0)

/*! \brief multiply a set of optical parameters to another. */
__ZEO_EXPORT zOpticalInfo *zOpticalInfoMul(const zOpticalInfo *oi1, const zOpticalInfo *oi2, zOpticalInfo *oi);

/*! \brief blend a pair of sets of optical parameters at a given ratio. */
__ZEO_EXPORT zOpticalInfo *zOpticalInfoBlend(const zOpticalInfo *oi1, const zOpticalInfo *oi2, double ratio, zOpticalInfo *oi, char *name);

/*! \brief convert the shininess to the roughness, and vice versa.
 *
 * zShininessToRoughness() converts the shininess \a shininess, namely, the exponent n of the
 * Blinn-Phong specular reflection model, to the roughness r = (2/(n+2))^(1/4).
 * A negative shininess is regarded as 0, which corresponds to the roughness 1.
 *
 * zRoughnessToShininess() converts the roughness \a roughness r in [0,1] to the shininess n = 2/r^4 - 2.
 * \return
 * zShininessToRoughness() returns the roughness.
 *
 * zRoughnessToShininess() returns the shininess. If \a roughness is zero, HUGE_VAL is returned.
 */
__ZEO_EXPORT double zShininessToRoughness(double shininess);
__ZEO_EXPORT double zRoughnessToShininess(double roughness);

/*! \brief convert the index of refraction to the reflectivity, and vice versa.
 *
 * zIORToReflectivity() converts the index of refraction \a ior n of a dielectric to the reflectivity
 * at normal incidence F0 = ((n-1)/(n+1))^2. A value less than 1 is regarded as 1.
 *
 * zReflectivityToIOR() converts the reflectivity at normal incidence \a reflectivity F0 of a dielectric
 * to the index of refraction n = (1+sqrt(F0))/(1-sqrt(F0)). A negative value is regarded as 0.
 *
 * They do not apply to metals, whose reflectivity is not given by the index of refraction.
 * \return
 * zIORToReflectivity() returns the reflectivity.
 *
 * zReflectivityToIOR() returns the index of refraction. If \a reflectivity is 1 or more, HUGE_VAL is
 * returned.
 */
__ZEO_EXPORT double zIORToReflectivity(double ior);
__ZEO_EXPORT double zReflectivityToIOR(double reflectivity);

/*! \brief tag to identify optical info. */
#define ZTK_TAG_ZEO_OPTIC              "zeo::optic"

#define ZTK_KEY_ZEO_OPTIC_NAME         "name"
#define ZTK_KEY_ZEO_OPTIC_AMBIENT      "ambient"
#define ZTK_KEY_ZEO_OPTIC_DIFFUSE      "diffuse"
#define ZTK_KEY_ZEO_OPTIC_SPECULAR     "specular"
#define ZTK_KEY_ZEO_OPTIC_REFLECTIVITY "reflectivity"
#define ZTK_KEY_ZEO_OPTIC_ROUGHNESS    "roughness"
#define ZTK_KEY_ZEO_OPTIC_SHININESS    "shininess"
#define ZTK_KEY_ZEO_OPTIC_OPACITY      "opacity"
#define ZTK_KEY_ZEO_OPTIC_ALPHA        "alpha"
#define ZTK_KEY_ZEO_OPTIC_TRANSMISSION "transmission"
#define ZTK_KEY_ZEO_OPTIC_IOR          "ior"

/*! \brief read an optical info from a ZTK format processor.
 * Each value is limited in the same way with the setters. The key shininess is converted to the
 * roughness. If the value of the key reflectivity is auto, the reflectivity is computed from the
 * index of refraction by zIORToReflectivity() regardless of the order of the keys (valid only for
 * dielectrics). Note that zOpticalInfoToZTK() and zOpticalInfoFPrintZTK() output the computed value.
 */
__ZEO_EXPORT zOpticalInfo *zOpticalInfoFromZTK(zOpticalInfo *oi, ZTK *ztk);
/*! \brief add an optical info to a ZTK format processor. */
__ZEO_EXPORT ZTK *zOpticalInfoToZTK(const zOpticalInfo *oi, ZTK *ztk);

/*! \brief print out an optical info to the current stream of a file. */
__ZEO_EXPORT void zOpticalInfoFPrintZTK(FILE *fp, const zOpticalInfo *oi);

/*! \struct zOpticalInfoArray
 * \brief array class of a set of optical parameters.
 *
 * In C++, the destructor destroys all elements of the array.
 */
#ifdef __cplusplus
ZEDA_DEF_ARRAY_CLASS( _zOpticalInfoArray, zOpticalInfo );
struct zOpticalInfoArray : public _zOpticalInfoArray {
  ZEO_ARRAY_DEF_CLASS_METHOD( zOpticalInfoArray, zOpticalInfo )
};
#else
ZEDA_DEF_ARRAY_CLASS( zOpticalInfoArray, zOpticalInfo );
#endif /* __cplusplus */

__END_DECLS

#ifdef __cplusplus
inline zOpticalInfo::zOpticalInfo(){ this->init(); }
inline zOpticalInfo::zOpticalInfo(zOpticalInfo &&src) noexcept {
  zOpticalInfoCopy( &src, this );
  zNameSetPtr( this, zNamePtr(&src) );
  zOpticalInfoInit( &src );
}
inline zOpticalInfo::~zOpticalInfo(){ this->destroy(); }
inline zOpticalInfo *zOpticalInfo::init(){ zOpticalInfoInit( this ); return this; }
inline void zOpticalInfo::destroy(){ zOpticalInfoDestroy( this ); }
/* The previous name is released after the operation, since the arguments might refer to it. */
inline zOpticalInfo *zOpticalInfo::create(float ar, float ag, float ab, float dr, float dg, float db, float sr, float sg, float sb, double roughness, double opacity, char *name){
  char *name_prev = zNamePtr(this);
  zOpticalInfoCreate( this, ar, ag, ab, dr, dg, db, sr, sg, sb, roughness, opacity, name );
  free( name_prev );
  return this;
}
inline zOpticalInfo *zOpticalInfo::create(float red, float green, float blue, char *name){
  char *name_prev = zNamePtr(this);
  zOpticalInfoCreateSimple( this, red, green, blue, name );
  free( name_prev );
  return this;
}
inline zOpticalInfo *zOpticalInfo::create(float red, float green, float blue){ return this->create( red, green, blue, NULL ); }
inline zRGB *zOpticalInfo::setAmbient(float red, float green, float blue){ return zOpticalInfoSetAmbient( this, red, green, blue ); }
inline zRGB *zOpticalInfo::setDiffuse(float red, float green, float blue){ return zOpticalInfoSetDiffuse( this, red, green, blue ); }
inline zRGB *zOpticalInfo::setSpecular(float red, float green, float blue){ return zOpticalInfoSetSpecular( this, red, green, blue ); }
inline zRGB *zOpticalInfo::setReflectivity(float red, float green, float blue){ return zOpticalInfoSetReflectivity( this, red, green, blue ); }
inline double zOpticalInfo::setRoughness(double roughness){ return zOpticalInfoSetRoughness( this, roughness ); }
inline double zOpticalInfo::setOpacity(double opacity){ return zOpticalInfoSetOpacity( this, opacity ); }
inline double zOpticalInfo::setTransmission(double transmission){ return zOpticalInfoSetTransmission( this, transmission ); }
inline double zOpticalInfo::setIOR(double ior){ return zOpticalInfoSetIOR( this, ior ); }
inline double zOpticalInfo::setShininess(double shininess){ zOpticalInfoSetShininess( this, shininess ); return this->shininess(); }
inline double zOpticalInfo::shininess() const { return zOpticalInfoShininess( this ); }
inline zOpticalInfo *zOpticalInfo::copy(zOpticalInfo *dest) const { return zOpticalInfoCopy( this, dest ); }
inline zOpticalInfo *zOpticalInfo::copy(zOpticalInfo &dest) const { return zOpticalInfoCopy( this, &dest ); }
inline zOpticalInfo *zOpticalInfo::clone(zOpticalInfo *dest) const {
  char *name_prev = zNamePtr(dest);
  if( dest == this ) return dest;
  if( !zOpticalInfoClone( this, dest ) ){
    zNameSetPtr( dest, name_prev );
    return NULL;
  }
  free( name_prev );
  return dest;
}
inline zOpticalInfo *zOpticalInfo::clone(zOpticalInfo &dest) const { return clone( &dest ); }
inline zOpticalInfo *zOpticalInfo::multiply(const zOpticalInfo *oi1, const zOpticalInfo *oi2){ return zOpticalInfoMul( oi1, oi2, this ); }
inline zOpticalInfo *zOpticalInfo::blend(const zOpticalInfo *oi1, const zOpticalInfo *oi2, double ratio){
  zNameFree( this );
  return zOpticalInfoBlend( oi1, oi2, ratio, this, NULL );
}
#endif /* __cplusplus */

#ifdef __cplusplus
/* C++ aliases */
namespace zeo { namespace optic {
inline double shininessToRoughness(double shininess){ return zShininessToRoughness( shininess ); }
inline double roughnessToShininess(double roughness){ return zRoughnessToShininess( roughness ); }
inline double iorToReflectivity(double ior){ return zIORToReflectivity( ior ); }
inline double reflectivityToIOR(double reflectivity){ return zReflectivityToIOR( reflectivity ); }
} } /* namespace zeo::optic */
#endif /* __cplusplus */

#endif /* __ZEO_RENDER_OPTIC_H__ */
