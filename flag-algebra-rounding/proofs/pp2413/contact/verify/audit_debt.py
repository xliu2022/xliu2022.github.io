"""Independent exact replay of the fixed-high-point inequality by polynomial bounds."""
S=100_000
COEFF={
       405:2,406:2,407:2,408:2,409:2,410:2,411:3,412:5,413:5,414:7,
       415:7,416:8,417:10,418:10,419:12,420:13,421:15,422:17,423:17,424:20,
       425:22,426:22,427:25,428:27,429:28,430:30,431:32,432:35,433:37,434:38,
       435:40,436:42,437:45,438:47,439:50,440:52,441:53,442:57,443:58,444:60,
       445:63,446:65,447:68,448:70,449:73,450:77,451:78,452:82,453:83,454:87,
       455:90,456:92,457:95,458:97,459:100,460:103,461:105,462:108,463:112,464:115,
       465:117,466:120,467:123,468:127,469:130,470:133,471:137,472:140,473:145,474:148,
       475:152,476:157,477:162,478:165,479:170,480:175,481:180,482:185,483:190,484:197,
       485:203,486:210,487:217,488:225,489:235,490:245,491:255,492:265,493:278,494:292,
       495:307,496:325,497:343,498:365,499:390,500:397,501:245,502:217,503:202,504:192,
       505:183,506:177,507:170,508:165,509:160,510:157,511:152,512:150,513:145,514:142,
       515:140,516:137,517:135,518:132,519:130,520:127,521:125,522:123,523:122,524:120,
       525:118,526:117,527:115,528:113,529:112,530:110,531:108,532:107,533:105,534:103,
       535:102,536:100,537:98,538:97,539:95,540:93,541:92,542:90,543:88,544:87,
       545:85,546:83,547:82,548:80,549:78,550:77,551:75,552:73,553:72,554:70,
       555:67,556:65,557:63,558:62,559:60,560:58,561:57,562:55,563:52,564:50,
       565:48,566:47,567:45,568:42,569:40,570:38,571:37,572:35,573:32,574:30,
       575:28,576:27,577:25,578:22,579:20,580:18,581:17,582:15,583:12,584:10,
       585:8,586:7,587:5,588:2,}

def cuts(A,t,v):
    # Exact local values before division by S^2. Test both boundaries and 
    # every interior stationary point of the two quadratics separately.
    yield (A*v,4)
    y=min(t,v)
    yield A*(v+y)**2+4*v*(t-y)*y,4*v
    if 4*v>A and v*(A+2*t)<y*(4*v-A):
        yield v*(A*(4*v-A)+(A+2*t)**2),4*(4*v-A)
    if v<t:
        yield A*t,1
        if 2*v<A+t<2*t: yield (A+t)**2,4

def polynomial_ok(m,n,l,z):
    # D = 105*S. Left and right after multiplying by D.
    D=105*S
    # For beta<=1 require m*beta^2 + (n-2m-2l) beta + l*(2+q)>=0
    a,b,c=m*D,(n-2*m-2*l)*D,l*(2*D+1000*z)
    if a+b+c<0:return False
    if -2*a<b<0 and b*b>4*a*c:return False
    # For 1<=beta<=1+q use s=(beta-1)/q.
    a,b,c=l*1000*z,(n-2*l)*1000*z,(n-m)*D+l*1000*z
    if a+b+c<0:return False
    if -2*a<b<0 and b*b>4*a*c:return False
    return True

def ok(a,b,c,d,e,f,k):
    if c>=b or e>=d:return True
    z=max(a-S,0)
    A,t=d-e,b-c
    # n actual lower bound N=(1-.34A/S)+k*(1-u/S)^2*S/(100*f)
    # common multiplier 100*S^2*f*den
    n=S*((100*S-34*A)*f+k*max(S-d,0)**2)
    l=37*z*S*S
    return all(polynomial_ok(576*num*f,n*den,l*den,z) for num,den in cuts(A,t,f))

def check(i):
    k=COEFF.get(i,0)
    cells=[(200*i,200*i+200,72000,148000,0,148000)]
    count=0
    while cells:
        box=cells.pop()
        if ok(*box,k):
            count+=1
            continue
        j=max((4,2,0),key=lambda j:box[j+1]-box[j])
        mid=(box[j]+box[j+1])//2
        if mid==box[j]: raise ArithmeticError(box)
        cells.append(box[:j]+(mid,)+box[j+1:])
        cells.append(box[:j+1]+(mid,)+box[j+2:])
    return count

if __name__=='__main__':
    if sum(COEFF.values())!=18101: raise ArithmeticError()
    print('Independent exact boxes',sum(map(check,range(360,740))))
