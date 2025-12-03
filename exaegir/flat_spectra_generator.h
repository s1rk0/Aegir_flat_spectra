// -*- mode: c++ ; -*-
/** \file exaegir/FLAT_spectra_generator.h
 * Author(s) : Francois Mauger <mauger@lpccaen.in2p3.fr>
 * Creation date: 2023-09-21
 * Last modified: 2023-09-21
 */

#ifndef EXAEGIR_FLAT_SPECTRA_GENERATOR_H
#define EXAEGIR_FLAT_SPECTRA_GENERATOR_H 1

// - Bayeux:
#include <genbb_help/i_genbb.h>
#include <datatools/utils.h>
#include <datatools/clhep_units.h>

// - ROOT:
#include <TRandom3.h> 
#include <TMath.h> 
#include <TVector3.h>

namespace exaegir {

  struct momentum_vector
  {   
    double pMag;
    double px;
    double py;
    double pz;
    double phi;
    double theta;
  };

  class flat_spectra_generator
    : public ::genbb::i_genbb
  {

  public:

    /// Constructor
    flat_spectra_generator();

    /// Destructor
    virtual ~flat_spectra_generator();

    /// Check if an external random engine can be plugged in
    bool can_external_random() const override;

    /// Check initialization status
    bool is_initialized() const override;

    /// Initialize the generator from configuration properties
    void initialize(const datatools::properties & config,
		    datatools::service_manager & srv_mgr_,
		    genbb::detail::pg_dict_type & pg_dict_) override;

    /// Reset the object
    void reset() override;

    /// Check is a next event is available
    bool has_next() override;

    double get_pMag(double T, double m);
    double sample_phi();
    double sample_theta();
    double sample_theta_diff(double k);
    double get_px(double pMag, double phi, double theta);
    double get_py(double pMag, double phi, double theta);
    double get_pz(double pMag, double theta);
    momentum_vector get_first_vector(double T, double m);
    momentum_vector get_pPrime(double T, double m, double k,momentum_vector p1);
    momentum_vector get_second_vector(double T, double m, double k, momentum_vector p1);

 
  protected:

    /// Load/generate a new event
    void _load_next(::genbb::primary_event & event_, bool compute_classification_ = true) override;

  private:
  
    void _at_reset_();

  private:
      
    bool            _initialized_       = false;          //!< Initialization flag
    const double    ELECTRON_MASS       = 0.5109989461;   // pdg mass used for momentum calculations
    const double    ANGULAR_CORRELATION = 0.0; 

    // Working data:
    TRandom3        r;
    double          T1, T2;                         // kinetic energy of the two electrons
    TVector3        v1, v2;                         // 3D vector (used in calculating angle between 2 vectors)
    momentum_vector p1, p2;                         // momentum vectors -> custom struct here

    // Configuration parameters:
    double _e_min, _e_max;

    GENBB_PG_REGISTRATION_INTERFACE(flat_spectra_generator)
      
  };
      
} // end of namespace exaegir

#endif // EXAEGIR_FLAT_SPECTRA_GENERATOR_H
