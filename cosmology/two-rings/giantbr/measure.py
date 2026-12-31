"""Reconstruct local relative positions of 51 visually identified Big Ring systems.
Source: A. M. Lopez, R. G. Clowes & G. M. Williger, A Big Ring on the Sky,
https://arxiv.org/pdf/2402.07591, section 4.2, figs 20–23. No catalogue values assumed.
Measured by hand from PDF pages with printed numbers 30–33.
Each original page is rendered at 1191 x 1684 pixels. Crop from (300,180)
to (950,670), resize to 975 x 735. Pixel coordinates of the colored markers are
recorded in ascending paper ID. Columns below are Fig.20 x,y; Fig.21 x;
Fig.22 x,y; Fig.23 x,y. Output is in Mpc at the present epoch.
Run: python measure.py. Requires only NumPy. The two additional projections
check consistency and distinguish the overlapping IDs 26 and 36 in Fig. 21. No input redshifts, no celestial coordinates.
"""
import numpy as np
from pathlib import Path
import io
pix = np.loadtxt(io.StringIO("""
729 342 646 750 338 689 319
747 322 339 585 584 518 130
734 274 742 810 267 776 342
691 395 674 737 294 669 374
702 374 482 635 448 566 252
712 375 288 528 603 452 139
717 296 337 561 569 515 130
683 402 443 597 467 524 250
732 194 328 567 585 557 75
641 466 444 565 442 482 296
698 244 403 585 507 569 154
698 244 386 575 521 558 143
670 348 329 520 548 471 168
691 229 511 642 420 637 211
627 459 659 680 268 609 421
707 163 345 557 557 569 82
612 471 468 556 406 483 324
579 505 633 628 261 556 446
569 530 582 590 293 512 432
663 109 495 612 415 664 163
617 162 692 691 237 744 316
521 504 643 588 220 539 475
490 576 503 484 309 414 441
490 580 441 447 356 375 408
598 93 462 542 403 624 165
584 78 560 589 320 684 219
449 522 465 429 314 396 414
398 529 468 392 282 375 440
535 102 641 598 229 704 297
526 119 413 459 398 556 179
386 525 301 285 403 270 350
372 552 717 518 75 507 601
363 576 694 497 87 479 603
348 603 421 326 289 297 467
347 593 502 372 226 349 509
505 75 566 531 269 657 256
339 565 381 296 314 284 432
355 507 471 361 255 368 451
338 443 608 428 140 469 508
448 94 411 397 354 534 201
292 487 252 184 386 218 346
280 513 303 205 339 235 392
282 401 425 277 247 353 411
297 317 459 309 230 414 388
369 78 287 264 404 433 158
325 114 484 345 227 521 303
256 261 405 246 247 387 351
274 213 463 293 213 448 356
284 126 273 190 365 372 206
266 189 516 319 168 487 378
248 205 515 304 158 472 393
"""))
# Paper's u0, v0 and w0. Fig.21 increases toward observer, hence opposite w0.
xyz = (pix[:, :3] - [505.5, 342.0, 475.9]) / [1.3996, -1.3996, -1.3996]
fig22 = (pix[:, 3:5] - [479.1, 338.3]) / [1.3505,-1.3505]
fig23 = (pix[:, 5:7] - [496.8, 318.9]) / [1.157,-1.157]
def check(axes, projection):
    a=xyz@np.asarray(axes).T
    # In-plane rotation makes system 1 lie on the positive abscissa.
    c, s = a[0]/np.linalg.norm(a[0])
    pred = a@np.array([[c,-s],[s,c]])
    if np.sum(pred[:,1]*projection[:,1])<0: pred[:,1]*=-1
    diff = pred-projection
    print('Discrepancies in Mpc, RMS per coordinate, max abs.', np.sqrt(np.mean(diff**2)), np.abs(diff).max())
    for i, d in enumerate(diff,1):
        if np.max(abs(d))>1.3: print(i, np.round(d,2))
    assert np.abs(diff).max()<1.1
check([[1,0,0],[0,0,-1]],fig22)
check([[1/np.sqrt(2),1/np.sqrt(2),0],[0,0,-1]],fig23)
print('Mean position',xyz.mean(0), 'range',np.ptp(xyz,0))
out = Path(__file__).with_name('inner.csv')
np.savetxt(out,np.c_[np.arange(1,52),xyz],fmt=['%d','%.1f','%.1f','%.1f'],delimiter=',',header='id,u_mpc,v_mpc,los_mpc',comments='')
