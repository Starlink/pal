/*
*+
*  Name:
*     palPa

*  Purpose:
*     HA, Dec to Parallactic Angle

*  Language:
*     Starlink ANSI C

*  Type of Module:
*     Library routine

*  Invocation:
*     double palPa( double ha, double dec, double phi );

*  Arguments:
*     ha = double (Given)
*        Hour angle in radians (Geocentric apparent)
*     dec = double (Given)
*        Declination in radians (Geocentric apparent)
*     phi = double (Given)
*        Observatory latitude in radians (geodetic)

*  Returned Value:
*     palPa = double
*        Parallactic angle in the range -pi to +pi.

*  Description:
*     Converts HA, Dec to Parallactic Angle.

*  Authors:
*     PTW: Patrick T. Wallace
*     TIMJ: Tim Jenness (JAC, Hawaii)
*     {enter_new_authors_here}

*  Notes:
*     - The parallactic angle at a point in the sky is the position
*       angle of the vertical, i.e. the angle between the direction to
*       the pole and to the zenith.  In precise applications care must
*       be taken only to use geocentric apparent HA,Dec and to consider
*       separately the effects of atmospheric refraction and telescope
*       mount errors.
*     - At the pole a zero result is returned.
*     - The cosine rule term is evaluated as sin(phi-dec) plus a
*       multiple of sin^2(ha/2), which is identical algebraically but
*       is exactly zero at the zenith for any rounding of the trigonometric
*       functions, so a zenith position is detected however the compiler
*       contracts the arithmetic.

*  History:
*     2012-03-02 (TIMJ):
*        Initial version
*        Adapted with permission from the Fortran SLALIB library.
*     2026-12-19 (TIMJ):
*        Evaluate the cosine term so that it is exactly zero at the
*        zenith.
*     {enter_further_changes_here}

*  Copyright:
*     Copyright (C) 1995 Rutherford Appleton Laboratory
*     Copyright (C) 2012 Science and Technology Facilities Council.
*     All Rights Reserved.

*  Licence:
*     This program is free software; you can redistribute it and/or
*     modify it under the terms of the GNU General Public License as
*     published by the Free Software Foundation; either version 3 of
*     the License, or (at your option) any later version.
*
*     This program is distributed in the hope that it will be
*     useful, but WITHOUT ANY WARRANTY; without even the implied
*     warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
*     PURPOSE. See the GNU General Public License for more details.
*
*     You should have received a copy of the GNU General Public License
*     along with this program; if not, write to the Free Software
*     Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston,
*     MA 02110-1301, USA.

*  Bugs:
*     {note_any_bugs_here}
*-
*/

#include "pal.h"

#include <math.h>

double palPa( double ha, double dec, double phi ) {
  double cp, sqsz, cqsz, shh;

  cp = cos(phi);
  sqsz = cp * sin(ha);

  /* sin(phi)cos(dec) - cos(phi)sin(dec)cos(ha), using
     cos(ha) = 1 - 2 sin^2(ha/2). */
  shh = sin( 0.5 * ha );
  cqsz = sin( phi - dec ) + 2.0 * cp * sin(dec) * shh * shh;
  if (sqsz == 0.0 && cqsz == 0.0) cqsz = 1.0;
  return atan2( sqsz, cqsz );
}
