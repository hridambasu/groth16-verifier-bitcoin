; Inputs:
; ra, rb: points P(x, y) and Q(x, y) respectively
; rc: value of lambda
; n: loop count

; Initialize f to 1
MOV f, 1

; Initialize t to P
MOV t, ra

; Iterate through each bit of the loop count
FOR i = n-1 TO 1 STEP -1
    ; Double f
    MUL1 f, f, f

    ; If the bit is 1, perform the following operations
    ANDBIT bit, n, i
    CMP bit, 1
    JE ADD_Q

    ; Update t: t = t + t
    ADD1 t.0, t.0, t.0
    ADD1 t.1, t.1, t.1

    JMP END_ITERATION

ADD_Q:
    ; Update t: t = t + Q
    ADD1 t.0, t.0, rb.0
    ADD1 t.1, t.1, rb.1

    ; Compute lambda = (t.y - lambda) * (t.x - ra.x)^-1
    SUB1 lambda_num, t.1, rc
    SUB1 lambda_den, t.0, ra.0
    INV lambda_den, lambda_den
    MUL1 lambda, lambda_num, lambda_den

    ; Compute beta = (lambda * (t.x - ra.x) - (t.y - ra.y)) * lambda^2
    MUL1 beta, lambda, lambda
    MUL1 beta, beta, lambda_den
    SUB1 beta_num, t.0, ra.0
    MUL1 beta, beta, beta_num
    SUB1 beta, beta, t.1
    MUL1 beta, beta, lambda

    ; Compute s = (Q.x * beta^2 - Q.y - t.x)
    MUL1 beta_sq, beta, beta
    MUL1 s, rb.0, beta_sq
    SUB1 s, s, rb.1
    SUB1 s, s, t.0

    ; Update f: f = f * s^2 * lambda^2
    MUL1 s_sq, s, s
    MUL1 f, f, s_sq
    MUL1 f, f, lambda
    MUL1 f, f, lambda

END_ITERATION:
ENDFOR

