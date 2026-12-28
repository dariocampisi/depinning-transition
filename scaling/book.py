"""Combine the new vector figures with captions."""
import fitz
from .plot import OUT

def assemble(pages):
    doc=fitz.open()
    ink=(.075,.17,.265)
    teal=(.015,.44,.416)
    for i,(stem,title,sub,interpretation,measurement) in enumerate(pages,5):
        h=735 if i==6 else 580
        p=doc.new_page(width=740,height=h)
        def write(x,y,s,size=11,bold=False,color=ink):
            p.insert_text((x,y),s,fontsize=size,fontname='hebo' if bold else 'helv',color=color)
        write(36,32,'ANP    /    DEPINNING TRANSITION',9,True,teal)
        write(303,32,'NUMERICAL RESULTS     /     SERIES 02',9,True,teal)
        write(647,32,f'FIG.   {i:02}',9,True)
        p.draw_line((36,43),(704,43),color=teal,width=.85)
        write(36,74,title,22,True)
        assert p.insert_textbox(fitz.Rect(36,86,705,115),sub,fontsize=11,color=ink)>=0
        with fitz.open(OUT/(stem+'.pdf')) as chart:
            p.show_pdf_page(fitz.Rect(32,113,708,h-191),chart,0)
        for y,key,value in [(h-165,'Interpretation',interpretation),(h-89,'Method',measurement)]:
            p.draw_line((36,y-14),(704,y-14),color=(.76,.82,.86),width=.6)
            write(36,y,key,10,True,teal)
            assert p.insert_textbox(fitz.Rect(142,y-11,704,y+53),value,fontsize=10.6,
                                    color=ink,fontname='helv',lineheight=1.28)>=0
        write(36,h-20,'Zero-temperature qEW line     /     Matched RMS pinning forces     /     Dimensionless units',9,color=(.32,.41,.49))
    doc.save(OUT/'scaling-figures.pdf',garbage=4,deflate=True)


if __name__=='__main__':
    assemble([
        ('05_disorder','Changing the disorder moves the threshold',
         'The force samples have the same variance, spatial correlations and interpolation rule in both media.',
         'The Gaussian landscape requires about 6% more drive. We estimate the threshold where the ratio W/(t v) has zero logarithmic slope. Each shaded band is a 95% bootstrap interval for that crossing. The absolute force scale depends on the microscopic model.',
         'Both scans use 2,048 sites, 36 landscapes and a time step of 1/16. We fit four doubling times from 512 to 4,096. Bars show 95% intervals from 2,000 resamples of whole landscapes. The same realization is reused across driving forces within a scan.'),
        ('06_collapse','Six observation times collapse onto one curve per medium',
         'Each row uses 24 independent lines of 8,192 sites. The time span covers a factor of 32.',
         'On the left, the bend in each spectrum moves toward longer wavelengths. On the right, one pair of fitted exponents brings all six spectra close together. This works even for the Gaussian run at 0.948, where velocity relaxation is sensitive to the chosen drive.',
         'The dotted lines mark the fitted interval. We minimize the scatter of the log spectra after rescaling, with no free shift for individual curves. The reported powers are effective exponents. The six times come from the same trajectories.'),
        ('07_relaxation','Geometry and velocity tell different parts of the story',
         'We compare the initial long runs at uniform drive 0.895 and Gaussian drive 0.948.',
         'The fixed-band estimates rise to 1.21 and 1.22. The Gaussian line initially advances faster, then slows more sharply. This is a reason to check nearby driving forces before comparing decay exponents. Shading gives pointwise 95% bootstrap intervals.',
         'Left. The fit uses wavenumbers 0.05 to 0.5. The dashed line uses the reference roughness exponent of Ferrero, Bustingorry and Kolton (2013), Phys. Rev. E 87, 032122. Right. We measure the mean displacement from t/2 to t divided by t/2.'),
        ('08_response','The same small force change matters more at late times',
         'We varied the drive on identical landscapes, keeping the time step and initial condition fixed.',
         'Blue denotes uniform knots and orange denotes Gaussian knots. Each legend entry gives the driving force. The separation between trajectories reveals why a slightly mistuned drive can bias a critical exponent inferred from velocity.',
         'Left. The ratio W/(t v) should level off near threshold. Right. The change in log mean speed between the outer forces divided by 0.006 estimates the local response. The bands are pointwise 95% bootstrap intervals. Finite force spacing limits this approximation.'),
        ('09_nearby','Velocity is particularly sensitive to the chosen drive',
         'The horizontal axis measures distance from the finite-time threshold for each distribution.',
         'Velocity decay changes sharply over a few thousandths in force. The spectral estimates near zero offset are more consistent with one another. We cannot distinguish a small difference in universal exponents from finite-time corrections with this sample.',
         'We fit six times from 512 to 16,384. Bars show 95% resampling intervals at each fixed force. Horizontal offsets use the fitted threshold and have additional uncertainty. Dashed lines show benchmarks 0.128 and 1.25 from Ferrero et al. (2013).'),
        ('10_summary','Different thresholds, similar scaling of the interface',
         'The longest runs use 8,192 sites, 24 independent landscapes per medium and a final time of 16,384.',
         'The Gaussian medium needs about 6.5% more drive. At the nearest sampled forces, 0.895 and 0.954, the same exponents align six spectra per medium. The Gaussian curves sit slightly higher. Similar scaling can coexist with different amplitudes.',
         'Left. We fit the time drift from 1,024 to 16,384. Shading gives 95% bootstrap intervals for the zeros. Right. We use z = 1.433 and roughness exponent 1.25 from Ferrero et al. (2013) at six times from 512 to 16,384, without fitting any shifts.')
    ])
