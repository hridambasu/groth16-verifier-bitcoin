; Inputs:
; ra, rb, rc: Registers containing x and y coordinates of points P and Q
; a, b: Coefficients of the elliptic curve equation
; M: Modulus for finite field arithmetic

; Outputs:
; rd: Register containing x and y coordinates of point R

EC_ADD:
    ; Compute slope m
    MUL1 rd, ra[0], rb[1] ; ra[0] * rb[1]
    MUL1 r1, ra[1], rb[0] ; ra[1] * rb[0]
    SUB1 r2, r1, rd       ; ra[1] * rb[0] - ra[0] * rb[1]
    ADD1 r3, rb[0], ra[0] ; ra[0] + rb[0]
    ADD1 r4, rb[1], ra[1] ; ra[1] + rb[1]
    MUL1 r5, r3, r3       ; (ra[0] + rb[0])²
    SUB1 r6, r5, r2       ; (ra[0] + rb[0])² - (ra[1] * rb[0] - ra[0] * rb[1])
    MUL1 r7, r4, r4       ; (ra[1] + rb[1])²
    SUB1 r8, r6, r7       ; (ra[0] + rb[0])² - (ra[1] * rb[0] - ra[0] * rb[1]) - (ra[1] + rb[1])²
    MUL1 r9, r3, r4       ; (ra[0] + rb[0]) * (ra[1] + rb[1])
    ADD1 r10, r8, r9      ; (ra[0] + rb[0])² - (ra[1] * rb[0] - ra[0] * rb[1]) - (ra[1] + rb[1])² + (ra[0] + rb[0]) * (ra[1] + rb[1])
    MUL1 r11, r2, rc[0]   ; (ra[1] * rb[0] - ra[0] * rb[1]) * x_rc
    MUL1 rd[0], r10, r10  ; m²
    ADD1 rd[0], rd[0], ra[0] ; m² + ra[0]
    ADD1 rd[0], rd[0], rb[0] ; m² + ra[0] + rb[0]
    SUB1 rd[0], r11, rd[0]   ; (ra[1] * rb[0] - ra[0] * rb[1]) * x_rc - (m² + ra[0] + rb[0])
    MUL1 r12, r3, rd[0]      ; m * (ra[0] - x_rc)
    SUB1 rd[1], r12, ra[1]   ; m * (ra[0] - x_rc) - ra[1]

    ; Check if P = Q
    ANDBIT r13, ra[0], rb    ; Check if x₁ = x₂
    ANDBIT r14, ra[1], rb[1] ; Check if y₁ = y₂
    ADD1 r15, r13, r14       ; If both conditions are met, r15 = 2, otherwise r15 = 0
    SUB1 r16, r15, 1         ; Subtract 1 to get r16 = 1 if P = Q, otherwise r16 = -1

    ; If P = Q, calculate slope of tangent line at point P
    MUL1 r17, ra[0], ra[0]   ; ra[0] * ra[0]
    MUL1 r18, r17, 3         ; 3 * (ra[0] * ra[0])
    ADD1 r19, r18, a         ; 3 * (ra[0] * ra[0]) + a
    MUL1 r20, ra[1], 2       ; 2 * ra[1]
    MUL1 r21, r20, r16       ; r16 * (2 * ra[1])
    MUL1 r22, r16, ra[0]     ; r16 * ra[0]
    ADD1 r23, r22, ra[0]     ; r16 * ra[0] + ra[0]
    MUL1 r24, r23, r23       ; (r16 * ra[0] + ra[0])²
    SUB1 r25, r24, 2 * ra[0] ; (r16 * ra[0] + ra[0])² - 2 * ra[0]
    MUL1 r26, r25, r20       ; (3 * (ra[0] * ra[0]) + a) * (2 * ra[1])
    SUB1 r27, r26, ra[1]     ; (3 * (ra[0] * ra[0]) + a) * (2 * ra[1]) - ra[1]

    ; Combine results based on P = Q condition
    AND rd[0],

