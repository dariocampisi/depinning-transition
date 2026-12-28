"""Assemble the four vector figures with captions. Requires PyMuPDF."""
import fitz
from .style import OUT

PAGES = [
('01_motion','How a frozen landscape arrests a line',
'The three lines started flat in the same medium. Only the driving force changed.',
'Faint profiles show the line at times 32, 64 and 96. The solid profiles show time 128. Each line contains 128 sites with periodic neighbours. The weakly driven line stops after moving just 2.36 height units on average. The fastest line advances 67.49 units.',
'One sample illustrates the dynamics. It cannot locate the transition. In particular, the green line can still be moving at time 128 even if it eventually stops.'),
('02_transport','A finite observation time can hide arrest',
'At F = 0.80 the speed of the longer lines falls by nearly a factor of 50 between the first and last windows shown.',
'Left. Each point averages the displacement per unit time across 32 landscapes. Bars give 95% bootstrap intervals. Right. A line counts as at rest when every site has absolute velocity below 0.0000001 at the final time. Bars are 95% Wilson intervals.',
'At F = 0.88, 26 of 64 short lines have stopped, compared with 0 of 32 longer ones. Requiring the residual criterion at all sampled times in the last quarter gives 16 and 0. The operational definition matters.'),
('03_threshold','A working threshold near 0.895',
'Velocity falls faster at lower drives. The width and speed together give a more sensitive test of the crossover.',
'For each of 48 landscapes, we used identical disorder at six forces. At each time t, speed is the displacement over the preceding half-window divided by its duration. The width is the square root of the disorder-averaged spatial variance. The right panel fits the log–log slope of their scaled ratio across four times.',
'The shaded band is the 95% bootstrap interval for the zero of the fitted line, from 0.8933 to 0.8970. Removing the earliest point moves the estimate to 0.8958. Systematic effects from size and time remain.'),
('04_roughness','Roughness depends on the scales we probe',
'A larger band of wavelengths develops a steep spectrum as the interface evolves.',
'The shaded band marks wavenumbers 0.05 to 0.5. We fit the logarithm of the mean spectrum versus log wavenumber in that band for 48 independent landscapes of 4,096 sites. A slope of minus one minus twice the roughness exponent gives the effective exponent at right.',
'At F = 0.895 and time 4,096 the fit gives 1.193. The reference value of 1.25 comes from Ferrero, Bustingorry and Kolton (2013), Phys. Rev. E 87, 032122. The evolution across time and force limits a direct comparison.'),
]


def build():
    doc=fitz.open()
    ink=(.075,.17,.265)
    teal=(.015,.44,.416)
    for i,(stem,title,sub,caption,note) in enumerate(PAGES,1):
        p=doc.new_page(width=740,height=580)
        def write(x,y,s,size=11,bold=False,color=ink):
            p.insert_text((x,y),s,fontsize=size,fontname='hebo' if bold else 'helv',color=color)
        write(36,32,'ANP    /    DEPINNING TRANSITION                                           NUMERICAL RESULTS     •     SERIES 01'.replace('•','/'),9,True,teal)
        write(667,32,f'{i:02} / 04',9,True)
        p.draw_line((36,43),(704,43),color=teal,width=.85)
        write(36,74,title,23,True)
        write(36,96,sub,11)
        with fitz.open(OUT/(stem+'.pdf')) as chart:
            p.show_pdf_page(fitz.Rect(34,112,706,389),chart,0)
        for y,key,value in [(415,'Measurement',caption),(491,'Interpretation',note)]:
            p.draw_line((36,y-14),(704,y-14),color=(.76,.82,.86),width=.6)
            write(36,y,key,10,True,teal)
            assert p.insert_textbox(fitz.Rect(142,y-11,704,y+53),value,fontsize=10.6,
                                    color=ink,fontname='helv',lineheight=1.28)>=0
        write(36,560,'Zero-temperature qEW line     /     Uniform random-field knots     /     Dimensionless units',9,color=(.32,.41,.49))
    doc.save(OUT/'depinning-figures.pdf',garbage=4,deflate=True)


if __name__=='__main__':
    build()
