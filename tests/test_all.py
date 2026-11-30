from astLib import *

def test_dl():
    assert(2834.89 < astCalc.dl(0.5) < 2834.90)


def test_wcs_comma_decimal_locale():
    """astWCS must give correct results under a locale whose decimal separator
    is ',' (WCSTools parses header values with the locale-sensitive atof), and
    must leave the caller's locale unchanged."""
    import locale
    import pytest
    from astropy.io import fits

    oldLocale = locale.setlocale(locale.LC_NUMERIC)
    for name in ["de_DE.UTF-8", "de_DE.utf8", "fr_FR.UTF-8", "fr_FR.utf8"]:
        try:
            locale.setlocale(locale.LC_NUMERIC, name)
            break
        except locale.Error:
            continue
    else:
        pytest.skip("no locale with ',' decimal separator available")

    try:
        assert locale.localeconv()['decimal_point'] == ','
        h = fits.Header()
        h['NAXIS'] = 2; h['NAXIS1'] = 1000; h['NAXIS2'] = 1000
        h['CTYPE1'] = 'RA---TAN'; h['CTYPE2'] = 'DEC--TAN'
        h['CRVAL1'] = 150.123456; h['CRVAL2'] = 2.654321
        h['CRPIX1'] = 500.5; h['CRPIX2'] = 500.5
        h['CDELT1'] = -0.000277778; h['CDELT2'] = 0.000277778
        for useAstropyWCS in [True, False]:
            wcs = astWCS.WCS(h, mode = 'pyfits', useAstropyWCS = useAstropyWCS)
            RADeg, decDeg = wcs.getCentreWCSCoords()
            assert abs(RADeg - 150.123456) < 1e-6
            assert abs(decDeg - 2.654321) < 1e-6
            assert abs(wcs.getPixelSizeDeg() - 0.000277778) < 1e-9
            RADeg, decDeg = wcs.pix2wcs(499.5, 499.5)
            assert abs(RADeg - 150.123456) < 1e-6
            assert abs(decDeg - 2.654321) < 1e-6
        # Caller's locale must be restored
        assert locale.localeconv()['decimal_point'] == ','
    finally:
        locale.setlocale(locale.LC_NUMERIC, oldLocale)
